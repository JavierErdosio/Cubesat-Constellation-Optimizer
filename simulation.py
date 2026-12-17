"""End-to-end coverage simulation shared by main.py, optimization.py and the validation scripts."""

from dataclasses import dataclass

import numpy as np

from constellation import R_EARTH_KM
from coverage import RevisitAccumulator, footprint_half_angle, revisit_statistics, satellite_accesses
from ephemeris import SIDEREAL_DAY_S, build_timeline
from propagation import eci_to_ecef, propagate

MAX_SAMPLES_PER_CHUNK = 2_000_000  # satellites x time samples propagated at once (~48 MB)


@dataclass(frozen=True)
class Sensor:
    fov_deg: float
    passive: bool = True  # passive sensors only acquire with daylight
    min_sun_elevation_deg: float = 10.0


@dataclass(frozen=True)
class SimulationSettings:
    duration_sidereal_days: float = 30.0
    step_s: float = 30.0
    epoch: str = "2026-03-20T12:00:00"  # UTC; fixes Earth orientation and Sun position at t = 0
    j2: bool = True  # secular J2 drift of the orbit (False = pure two-body motion, as in the thesis)
    swath_model: str = "strip"  # "strip" (swept footprint) or "snapshot" (instantaneous footprint)
    min_gap_h: float = 0.033  # shorter gaps are considered part of the same pass
    iqr_factor: float = 0.5


def make_timeline(settings):
    return build_timeline(settings.epoch, settings.duration_sidereal_days * SIDEREAL_DAY_S, settings.step_s)


def propagate_constellation(constellation, timeline, j2=False):
    """ECI positions [km] of every satellite over the whole time line, shape (n_sat, n_t, 3)."""
    return propagate(constellation.elements(), timeline.t_s, j2)


def simulate_coverage(constellation, sensor, grid, timeline, settings):
    """Revisit statistics of ``constellation`` over ``grid``.

    The time line is processed in chunks (and positions are never stored for
    the whole simulation), so memory usage does not grow with duration or with
    the number of satellites.
    """
    elements = constellation.elements()
    n_t = timeline.t_s.size
    acc = RevisitAccumulator(len(grid), n_t)
    chunk = max(1000, MAX_SAMPLES_PER_CHUNK // len(elements))
    min_sun = np.sin(np.deg2rad(sensor.min_sun_elevation_deg))

    for start in range(0, n_t - 1, chunk):
        stop = min(start + chunk, n_t - 1)
        window = slice(start, stop + 1)  # one extra sample closes the last swept segment
        r_eci = propagate(elements, timeline.t_s[window], settings.j2)
        r_ecef = eci_to_ecef(r_eci, timeline.gmst[window])
        radius = np.linalg.norm(r_eci, axis=-1)
        half_angle = footprint_half_angle(radius - R_EARTH_KM, sensor.fov_deg)
        u_sat = r_ecef / radius[..., None]

        ks, ps = [], []
        for s in range(len(elements)):
            step_angle = np.arccos(np.clip(np.einsum("ij,ij->i", u_sat[s, 1:], u_sat[s, :-1]), -1, 1))
            reach = grid.radius + half_angle[s] + np.r_[step_angle, step_angle[-1]]
            usable = u_sat[s] @ grid.center >= np.cos(np.minimum(reach, np.pi))
            usable[:-1] |= usable[1:]  # keep segments that end near the territory
            if sensor.passive:
                # Sun elevation at the sub-satellite point (dot product is frame invariant).
                cos_zenith = np.einsum("ij,ij->i", r_eci[s], timeline.sun_eci[window]) / radius[s]
                usable &= cos_zenith >= min_sun
            k, p = satellite_accesses(u_sat[s], half_angle[s], usable, grid, settings.swath_model,
                                      last_is_final=stop == n_t - 1)
            ks.append(k + start)
            ps.append(p)
        acc.add(np.concatenate(ks), np.concatenate(ps))

    return revisit_statistics(acc, timeline.dt_h, settings.min_gap_h, settings.iqr_factor)

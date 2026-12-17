"""Simulation time line: epoch, Earth orientation and Sun direction (astropy)."""

from dataclasses import dataclass

import numpy as np
from astropy import units as u
from astropy.coordinates import TETE, get_sun
from astropy.time import Time
from astropy.utils import iers

# Use the IERS tables bundled with astropy: no network access during long
# optimisation runs; epochs outside the tables only lose sub-second UT1 accuracy.
# auto_max_age = None accepts predictions from old tables; otherwise astropy raises
# an error for future epochs once the installed tables are more than 30 days old.
iers.conf.auto_download = False
iers.conf.auto_max_age = None
iers.conf.iers_degraded_accuracy = "warn"

SIDEREAL_DAY_S = 86164.0905
EARTH_ROTATION_RATE = 2 * np.pi / SIDEREAL_DAY_S  # [rad/s], GMST rate
SUN_SAMPLE_S = 3600.0  # the Sun moves ~0.04 deg/h, so hourly samples + interpolation suffice


@dataclass(frozen=True)
class Timeline:
    epoch: Time
    t_s: np.ndarray  # seconds since epoch
    gmst: np.ndarray  # Greenwich mean sidereal angle [rad]
    sun_eci: np.ndarray  # unit vector towards the Sun, shape (n_t, 3)

    @property
    def dt_h(self):
        return (self.t_s[1] - self.t_s[0]) / 3600.0

    @property
    def hours(self):
        return self.t_s / 3600.0


def sun_of_date(time):
    """Sun direction referred to the equator and equinox of date.

    ``get_sun`` uses the J2000 axes, which precession has moved ~0.37 deg by 2026, while
    the sidereal time used for the Earth rotation is measured from the equinox of date.
    """
    return get_sun(time).transform_to(TETE(obstime=time))


def raan_for_ltan(epoch, ltan_h):
    """RAAN [deg] whose ascending node crosses the equator at local solar time ``ltan_h`` at ``epoch``.

    Useful for sun-synchronous orbits, whose node is usually specified by its
    local time (e.g. a 10:00 descending node is a 22:00 ascending node).
    """
    sun_ra = sun_of_date(Time(epoch, scale="utc")).ra.to_value(u.deg)
    return float(np.mod(sun_ra + 15.0 * (ltan_h - 12.0), 360.0))


def build_timeline(epoch, duration_s, step_s):
    epoch = Time(epoch, scale="utc")
    t_s = np.arange(0.0, duration_s + 0.5 * step_s, step_s)

    gmst0 = epoch.sidereal_time("mean", "greenwich").to_value(u.rad)
    gmst = np.mod(gmst0 + EARTH_ROTATION_RATE * t_s, 2 * np.pi)

    t_sun = np.arange(0.0, t_s[-1] + 2 * SUN_SAMPLE_S, SUN_SAMPLE_S)
    sun = sun_of_date(epoch + t_sun * u.s).cartesian.xyz.value.T
    sun_eci = np.column_stack([np.interp(t_s, t_sun, sun[:, k]) for k in range(3)])
    sun_eci /= np.linalg.norm(sun_eci, axis=1, keepdims=True)
    return Timeline(epoch, t_s, gmst, sun_eci)

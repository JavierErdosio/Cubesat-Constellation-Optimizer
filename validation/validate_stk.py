"""Compare maximum revisit times with the STK values published by Crisp, Livadiotti and Roberts.

"A Semi-Analytical Method for Calculating Revisit Time for Satellite Constellations
with Discontinuous Coverage", arXiv:1807.02021, tables 1 to 3. Every case uses circular
orbits with J2, a sensor limited by a minimum elevation angle, no lighting
constraint and 60 days of simulation. The value is the longest gap found at any
longitude of the target latitude.

Usage:
    python validation/validate_stk.py    # takes a few minutes
"""

import sys
from dataclasses import dataclass, replace
from pathlib import Path

import geopandas as gpd
import numpy as np
from scipy.spatial import KDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import simulation  # noqa: E402
from constellation import R_EARTH_KM, Constellation  # noqa: E402
from coverage import TerritoryGrid, unit_vectors  # noqa: E402
from simulation import Sensor, SimulationSettings, make_timeline, simulate_coverage  # noqa: E402

SETTINGS = SimulationSettings(duration_sidereal_days=60 * 1.0027379, step_s=10)
LONGITUDE_STEP_DEG = 0.2
SAMPLES_PER_CHUNK = 6000  # wide footprints over a full parallel need small chunks to fit in memory


@dataclass(frozen=True)
class Walker(Constellation):
    """Constellation with the Walker phasing parameter F between adjacent planes."""

    f: int = 0

    def elements(self):
        el = super().elements()
        return replace(el, nu0=el.nu0 + 2 * np.pi * self.f * el.plane / self.n_sats)


def stk_cases():
    """(description, constellation, minimum elevation [deg], latitude [deg], STK maximum revisit time [h])"""
    cases: list[tuple[str, Constellation, float, float, float]] = []
    for h, i, eps, stk in [
            (400, 20, 10, 9.78), (400, 20, 40, 24.65), (400, 60, 10, 13.08), (400, 60, 40, 59.37),
            (800, 20, 10, 5.32), (800, 20, 40, 10.79), (800, 60, 10, 10.76), (800, 60, 40, 23.48),
            (550, 97.59, 20, 109.30), (700, 98.19, 30, 35.38)]:
        cases.append((f"{h} km, i = {i} deg, elevation {eps} deg", Constellation(1, 1, 0, h, i), eps, 0, stk))
    for lat, stk in zip(range(0, 85, 5), [
            72.59, 84.38, 60.65, 60.60, 36.88, 36.83, 23.65, 35.78, 35.83, 35.88, 25.23, 14.46, 14.41, 14.36,
            14.32, 14.28, 14.25]):
        cases.append((f"500 km, i = 97.41 deg, latitude {lat} deg", Constellation(1, 1, 0, 500, 97.41), 30, lat, stk))
    for h, i, eps, f, stk in [(700, 90, 0, 0, 2.30), (1100, 86, 10, 0, 4.25), (1500, 96, 20, 1, 3.38)]:
        cases.append((f"Walker 3/3/{f}, {h} km, i = {i} deg", Walker(3, 1, 0, h, i, f=f), eps, 0, stk))
    return cases


def parallel(latitude_deg):
    """Grid with every longitude of one latitude."""
    lon = np.arange(-180, 180, LONGITUDE_STEP_DEG)
    lat = np.full(lon.size, latitude_deg)
    lonlat = np.column_stack((lon, lat))
    unit = unit_vectors(lat, lon)
    territory = gpd.GeoDataFrame(geometry=gpd.points_from_xy(lon, lat), crs="EPSG:4326")
    north_pole = np.array([0.0, 0.0, 1.0])
    return TerritoryGrid(territory, lonlat, lonlat, unit, north_pole, np.pi, KDTree(unit))


def equivalent_fov(altitude_km, elevation_deg):
    """Full cone aperture [deg] whose edge sees the satellite at ``elevation_deg``."""
    return 2 * np.degrees(np.arcsin(R_EARTH_KM * np.cos(np.radians(elevation_deg)) / (R_EARTH_KM + altitude_km)))


if __name__ == "__main__":
    simulation.MAX_SAMPLES_PER_CHUNK = SAMPLES_PER_CHUNK
    timeline = make_timeline(SETTINGS)
    print("| Case | STK [h] | Simulated [h] | Error |")
    print("|:--|--:|--:|--:|")
    for description, constellation, elevation, latitude, stk_h in stk_cases():
        sensor = Sensor(equivalent_fov(constellation.periapsis_alt_km, elevation), passive=False)
        stats = simulate_coverage(constellation, sensor, parallel(latitude), timeline, SETTINGS)
        print(f"| {description} | {stk_h:.2f} | {stats.max_h:.2f} | {100 * (stats.max_h / stk_h - 1):+.2f} % |",
              flush=True)

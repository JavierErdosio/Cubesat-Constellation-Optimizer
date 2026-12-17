"""Reproduce the validation cases of ResultValidation.md (thesis section 3.3.7).

Each mission is simulated for three durations (20, 25 and 30 times the
expected revisit time, as the thesis requires at least 20) and the filtered
mean revisit times are averaged.

Usage:
    python validation/validate_missions.py                          # all missions, default settings
    python validation/validate_missions.py trmm --days 12 15        # one mission, custom durations
    python validation/validate_missions.py --no-j2 --swath snapshot # thesis model (two-body, instantaneous footprint)
"""

import argparse
import sys
from dataclasses import replace
from pathlib import Path
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from constellation import Constellation  # noqa: E402
from coverage import TerritoryGrid  # noqa: E402
from ephemeris import raan_for_ltan  # noqa: E402
from propagation import repeat_ground_track_altitude  # noqa: E402
from simulation import Sensor, SimulationSettings, make_timeline, simulate_coverage  # noqa: E402

TERRITORY_FILE = ROOT / "territories" / "puerto_rico.geojson"
GRID_SPACING_M = 5000
EPSG = 3857
DURATION_FACTORS = (20, 25, 30)  # simulated time / expected revisit time


def missions(epoch, j2=True):
    """name: (constellation, sensor, expected mean revisit [h])"""
    # Landsat flies the WRS-2 grid (233 revolutions every 16 days); its nominal 705 km
    # altitude is ~5 km above the altitude that closes that repeat cycle in this model.
    landsat_alt_km = repeat_ground_track_altitude(233, 16, 98.2, j2=True) if j2 else 705
    return {
        # Sun-synchronous missions: the node is placed at its real local time.
        "landsat": (Constellation(1, 2, 0.0, landsat_alt_km, 98.2, arg_periapsis_deg=270,
                                  raan_offset_deg=raan_for_ltan(epoch, 22.0)),  # 10:00 descending node
                    Sensor(15, passive=True), 192.0),
        "oceansat": (Constellation(1, 1, 0.0, 720, 98.2, arg_periapsis_deg=270,
                                   raan_offset_deg=raan_for_ltan(epoch, 0.0)),  # 12:00 descending node
                     Sensor(90, passive=True), 48.0),
        "trmm": (Constellation(1, 1, 0.0, 403, 35.0, arg_periapsis_deg=270), Sensor(95, passive=False), 11.5),
    }


def run(names, days=None, base=SimulationSettings(), verbose=True):
    grid = TerritoryGrid.from_geojson(TERRITORY_FILE, GRID_SPACING_M, EPSG)
    cases = missions(base.epoch, base.j2)
    if verbose:
        print(f"{len(grid)} grid points, J2={base.j2}, swath model={base.swath_model}, epoch={base.epoch}")
        print("| Mission | Days | Expected [h] | Simulated [h] | Error | Coverage | Runtime |")
        print("|:--|:--|--:|--:|--:|--:|--:|")
    results = {}
    for name in names:
        constellation, sensor, expected_h = cases[name]
        durations = days or [round(f * expected_h / 24) for f in DURATION_FACTORS]
        t0 = perf_counter()
        runs = []
        for d in durations:
            settings = replace(base, duration_sidereal_days=d)
            runs.append(simulate_coverage(constellation, sensor, grid, make_timeline(settings), settings))
        mean_h = np.mean([s.filtered_mean_h for s in runs])
        coverage = np.mean([s.coverage_pct for s in runs])
        results[name] = (mean_h, expected_h, runs)
        if verbose:
            print(f"| {name} | {', '.join(f'{d:g}' for d in durations)} | {expected_h:.2f} | {mean_h:.2f} "
                  f"| {100 * (mean_h - expected_h) / expected_h:+.2f} % | {coverage:.1f} % "
                  f"| {perf_counter() - t0:.1f} s |")
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("missions", nargs="*", default=["landsat", "oceansat", "trmm"],
                        choices=["landsat", "oceansat", "trmm"])
    parser.add_argument("--days", type=float, nargs="+", help="simulated sidereal days (results are averaged)")
    parser.add_argument("--step", type=float, default=SimulationSettings.step_s, help="time step [s]")
    parser.add_argument("--epoch", default=SimulationSettings.epoch)
    parser.add_argument("--no-j2", action="store_true", help="pure two-body motion (thesis model)")
    parser.add_argument("--swath", default=SimulationSettings.swath_model, choices=["strip", "snapshot"])
    args = parser.parse_args()
    run(args.missions, args.days,
        SimulationSettings(step_s=args.step, epoch=args.epoch, j2=not args.no_j2, swath_model=args.swath))

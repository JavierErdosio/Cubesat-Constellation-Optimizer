"""Multi-objective constellation optimisation with Optuna (thesis section 3.3.5).

The revisit objective is the mean wait for the next observation, not the filtered
mean of thesis Eq. 3.7: that filter discards the long gaps left by satellites that
pass close together, so it rewards clustering them. It is averaged over both
solstices, because designs tuned to a single epoch can leave very long gaps in other
seasons. The coverage and maximum gap limits can be checked at additional epochs.

The storage URL is read from the OPTUNA_STORAGE environment variable, e.g.
    mysql+pymysql://user:password@localhost:3306/optuna_db
so that credentials are not stored in the source code.

Trials are never pruned: the multi-objective TPE sampler fails when it finds too
few completed trials. The altitude limit is built into the eccentricity range and
the coverage and maximum gap limits are declared to the sampler as constraints.
"""

import math
import os
from dataclasses import replace

import optuna

from constellation import Constellation, max_eccentricity
from coverage import TerritoryGrid
from simulation import Sensor, SimulationSettings, make_timeline, simulate_coverage

STORAGE = os.environ.get("OPTUNA_STORAGE", "mysql+pymysql://user:password@localhost:3306/optuna_db")
STUDY_NAME = "constellationOptimization"  # use a new name whenever the configuration changes
TRIALS = 500
STARTUP_TRIALS = 300  # random trials before the TPE sampler starts modelling

# Example configuration: replace it with your own mission.
TERRITORY_FILE = "territory.geojson"  # WGS84 polygon
GRID_SPACING_M = 40000  # distance between grid points; a coarse grid keeps every trial fast
EPSG = 3857  # projected CRS used to build the grid (3857 = Web Mercator); prefer a local one

MAX_ALTITUDE_KM = 1500  # e.g. limited by the sensor spatial resolution
MIN_COVERAGE_PCT = 95  # trials observing less of the territory are infeasible
MAX_REVISIT_H = 48  # trials leaving any point unobserved for longer are infeasible
SENSOR = Sensor(fov_deg=20, passive=True)
SETTINGS = SimulationSettings(duration_sidereal_days=30, step_s=30)
# Start of each simulation (UTC). Solstices of the southern hemisphere: swap the names for the northern one.
EPOCHS = {"summer": "2026-12-21T12:00:00", "winter": "2026-06-21T12:00:00"}
# Other epochs where only the constraints are checked, e.g. the worst months: {"may": "2026-05-21T12:00:00"}
CHECK_EPOCHS = {}


def objective(trial, grid, timelines):
    sats_per_plane = trial.suggest_int("sats_per_plane", 5, 10)
    n_planes = trial.suggest_int("n_planes", 3, 10)
    periapsis_alt_km = trial.suggest_int("periapsis_alt_km", 600, MAX_ALTITUDE_KM, step=10)
    # Only eccentricities that keep the apoapsis below the maximum altitude.
    e_max = math.floor(1000 * max_eccentricity(periapsis_alt_km, MAX_ALTITUDE_KM)) / 1000
    eccentricity = trial.suggest_float("eccentricity", 0.0, e_max, step=0.001)
    inclination_deg = trial.suggest_float("inclination_deg", 41, 90, step=0.1)
    phasing_arc_deg = trial.suggest_int("phasing_arc_deg", 10, 360, step=5)

    constellation = Constellation(n_planes, sats_per_plane, eccentricity, periapsis_alt_km,
                                  inclination_deg, arg_periapsis_deg=90, phasing_arc_deg=phasing_arc_deg)
    # Average wait of the solstices; worst coverage and maximum gap of every epoch.
    waits_h, filtered_h, max_h, coverage_pct = [], [], [], []
    for name, timeline in timelines.items():
        stats = simulate_coverage(constellation, SENSOR, grid, timeline, SETTINGS)
        no_revisit_h = float(timeline.hours[-1])  # used when nothing is revisited during the whole simulation
        max_h.append(float(stats.max_h) if stats.has_revisits else no_revisit_h)
        coverage_pct.append(float(stats.coverage_pct))
        if name in EPOCHS:
            wait_h = float(stats.mean_wait_h) if stats.has_revisits else no_revisit_h
            trial.set_user_attr(f"mean_wait_{name}_h", wait_h)
            waits_h.append(wait_h)
            filtered_h.append(float(stats.filtered_mean_h))
    trial.set_user_attr("coverage_pct", min(coverage_pct))
    trial.set_user_attr("max_revisit_h", max(max_h))
    trial.set_user_attr("filtered_mean_revisit_h", sum(filtered_h) / len(filtered_h))  # thesis Eq. 3.7, for reference
    # A trial is feasible when every value is <= 0.
    trial.set_user_attr("constraints", [MIN_COVERAGE_PCT - min(coverage_pct), max(max_h) - MAX_REVISIT_H])
    return sum(waits_h) / len(waits_h), sats_per_plane, n_planes, eccentricity, periapsis_alt_km


def design_constraints(trial):
    return trial.user_attrs["constraints"]


if __name__ == "__main__":
    # Grid and time lines are identical for every trial: build them once.
    grid = TerritoryGrid.from_geojson(TERRITORY_FILE, GRID_SPACING_M, EPSG)
    epochs = {**EPOCHS, **CHECK_EPOCHS}
    timelines = {name: make_timeline(replace(SETTINGS, epoch=epoch)) for name, epoch in epochs.items()}
    study = optuna.create_study(
        sampler=optuna.samplers.TPESampler(n_startup_trials=STARTUP_TRIALS, constraints_func=design_constraints),
        directions=["minimize"] * 5,
        storage=STORAGE,
        study_name=STUDY_NAME,
        load_if_exists=True,
    )
    study.set_metric_names(["mean_wait_h", "sats_per_plane", "n_planes", "eccentricity", "periapsis_alt_km"])
    study.optimize(lambda trial: objective(trial, grid, timelines), n_trials=TRIALS, n_jobs=-1, gc_after_trial=True)

    # A multi-objective study has a Pareto front (feasible trials only) instead of a single best trial.
    print("Pareto-optimal trials:")
    for t in study.best_trials:
        print(f"  #{t.number}: values={t.values}, params={t.params}")

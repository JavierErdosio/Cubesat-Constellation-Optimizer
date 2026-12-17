"""Multi-objective constellation optimisation with Optuna (thesis section 3.3.5).

The revisit objective is the mean wait for the next observation, not the filtered
mean of thesis Eq. 3.7: that filter discards the long gaps left by satellites that
pass close together, so it rewards clustering them.

The storage URL is read from the OPTUNA_STORAGE environment variable, e.g.
    mysql+pymysql://user:password@localhost:3306/optuna_db
so that credentials are not stored in the source code.

Trials are never pruned: the multi-objective TPE sampler fails when it finds too
few completed trials. The altitude limit is built into the eccentricity range and
insufficient coverage is declared to the sampler as a violated constraint.
"""

import math
import os

import optuna

from constellation import Constellation, max_eccentricity
from coverage import TerritoryGrid
from simulation import Sensor, SimulationSettings, make_timeline, simulate_coverage

STORAGE = os.environ.get("OPTUNA_STORAGE", "mysql+pymysql://root:password@localhost:3306/optuna_db")
STUDY_NAME = "constellationOptimization_v3"
TRIALS = 500
STARTUP_TRIALS = 300  # random trials before the TPE sampler starts modelling

TERRITORY_FILE = "territories/argentina.geojson"
GRID_SPACING_M = 40000
EPSG = 5343  # POSGAR 2007 / Argentina 3

MAX_ALTITUDE_KM = 1650  # thesis section 3.2
MIN_COVERAGE_PCT = 95  # trials observing less of the territory are infeasible
SENSOR = Sensor(fov_deg=20.6, passive=True)  # Arrok camera: 200 km swath from 550 km
SETTINGS = SimulationSettings(duration_sidereal_days=30, step_s=30)


def objective(trial, grid, timeline):
    sats_per_plane = trial.suggest_int("sats_per_plane", 5, 40)
    n_planes = trial.suggest_int("n_planes", 3, 10)
    periapsis_alt_km = trial.suggest_int("periapsis_alt_km", 600, MAX_ALTITUDE_KM, step=10)
    # Only eccentricities that keep the apoapsis below the maximum altitude.
    e_max = math.floor(1000 * max_eccentricity(periapsis_alt_km, MAX_ALTITUDE_KM)) / 1000
    eccentricity = trial.suggest_float("eccentricity", 0.0, e_max, step=0.001)
    inclination_deg = trial.suggest_float("inclination_deg", 41, 90, step=0.1)
    phasing_arc_deg = trial.suggest_int("phasing_arc_deg", 10, 360, step=5)

    constellation = Constellation(n_planes, sats_per_plane, eccentricity, periapsis_alt_km,
                                  inclination_deg, arg_periapsis_deg=90, phasing_arc_deg=phasing_arc_deg)
    stats = simulate_coverage(constellation, SENSOR, grid, timeline, SETTINGS)
    trial.set_user_attr("coverage_pct", float(stats.coverage_pct))
    trial.set_user_attr("max_revisit_h", float(stats.max_h))
    trial.set_user_attr("filtered_mean_revisit_h", float(stats.filtered_mean_h))  # thesis Eq. 3.7, for reference
    if stats.has_revisits:
        wait_h = float(stats.mean_wait_h)
        violation = MIN_COVERAGE_PCT - float(stats.coverage_pct)  # feasible when <= 0
    else:
        wait_h = float(timeline.hours[-1])  # no revisit during the whole simulation
        violation = 100.0
    trial.set_user_attr("constraint", violation)
    return wait_h, sats_per_plane, n_planes, eccentricity, periapsis_alt_km


def coverage_constraint(trial):
    return (trial.user_attrs["constraint"],)


if __name__ == "__main__":
    # Grid and time line are identical for every trial: build them once.
    grid = TerritoryGrid.from_geojson(TERRITORY_FILE, GRID_SPACING_M, EPSG)
    timeline = make_timeline(SETTINGS)
    study = optuna.create_study(
        sampler=optuna.samplers.TPESampler(n_startup_trials=STARTUP_TRIALS, constraints_func=coverage_constraint),
        directions=["minimize"] * 5,
        storage=STORAGE,
        study_name=STUDY_NAME,
        load_if_exists=True,
    )
    study.set_metric_names(["mean_wait_h", "sats_per_plane", "n_planes", "eccentricity", "periapsis_alt_km"])
    study.optimize(lambda trial: objective(trial, grid, timeline), n_trials=TRIALS, n_jobs=-1, gc_after_trial=True)

    # A multi-objective study has a Pareto front (feasible trials only) instead of a single best trial.
    print("Pareto-optimal trials:")
    for t in study.best_trials:
        print(f"  #{t.number}: values={t.values}, params={t.params}")

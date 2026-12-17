import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from constellation import MU_EARTH_KM3_S2, R_EARTH_KM, Constellation, max_eccentricity  # noqa: E402
from coverage import (RevisitAccumulator, _distance_to_arc, footprint_half_angle,  # noqa: E402
                      revisit_statistics, unit_vectors)
from ground_track import break_at_antimeridian  # noqa: E402
from propagation import eci_to_ecef, geocentric_lat_lon, propagate, secular_rates, solve_kepler  # noqa: E402


def perifocal_state(c):
    """Independent state vector (Curtis, Algorithm 4.5) of the first satellite of ``c``."""
    el = c.elements()
    e, i, O, w, nu = el.e[0], el.inc[0], el.raan[0], el.argp[0], el.nu0[0]
    h = np.sqrt(MU_EARTH_KM3_S2 * el.a[0] * (1 - e**2))
    r_pf = h**2 / MU_EARTH_KM3_S2 / (1 + e * np.cos(nu)) * np.array([np.cos(nu), np.sin(nu), 0])
    v_pf = MU_EARTH_KM3_S2 / h * np.array([-np.sin(nu), e + np.cos(nu), 0])

    def R3(a):
        return np.array([[np.cos(a), np.sin(a), 0], [-np.sin(a), np.cos(a), 0], [0, 0, 1]])

    def R1(a):
        return np.array([[1, 0, 0], [0, np.cos(a), np.sin(a)], [0, -np.sin(a), np.cos(a)]])

    Q = (R3(w) @ R1(i) @ R3(O)).T
    return np.r_[Q @ r_pf, Q @ v_pf]


def test_kepler_solution():
    e = np.array([0.0, 0.1, 0.5, 0.9])[:, None]
    M = np.linspace(0, 2 * np.pi, 50)[None, :] * np.ones_like(e)
    E = solve_kepler(M, e * np.ones_like(M))
    assert np.allclose(E - e * np.sin(E), M, atol=1e-11)


def test_analytic_propagation_matches_numerical_integration():
    c = Constellation(1, 1, 0.1, 600, 40, arg_periapsis_deg=90, phasing_arc_deg=360)
    t = np.linspace(0, 2 * 86400, 2000)

    def two_body(_, y):
        r = y[:3]
        return np.r_[y[3:], -MU_EARTH_KM3_S2 * r / np.linalg.norm(r) ** 3]

    sol = solve_ivp(two_body, [0, t[-1]], perifocal_state(c), t_eval=t, method="DOP853", rtol=1e-12, atol=1e-12)
    r = propagate(c.elements(), t)[0]
    assert np.max(np.linalg.norm(r - sol.y[:3].T, axis=1)) < 1e-3  # km


def test_sun_synchronous_raan_drift_with_j2():
    c = Constellation(1, 1, 0.0, 705, 98.2)
    _, raan_dot, _ = secular_rates(c.elements(), j2=True)
    assert np.rad2deg(raan_dot[0]) * 86400 == pytest.approx(360 / 365.2422, rel=0.02)


def test_constellation_layout():
    c = Constellation(4, 5, 0.028, 870, 58, phasing_arc_deg=110)
    el = c.elements()
    assert len(el) == 20
    assert np.allclose(np.rad2deg(np.unique(el.raan)), [0, 90, 180, 270])
    assert np.allclose(np.rad2deg(el.nu0[:5]), [0, 22, 44, 66, 88])
    assert c.apoapsis_alt_km == pytest.approx(2 * c.semi_major_axis_km - 2 * R_EARTH_KM - 870)
    assert max_eccentricity(870, c.apoapsis_alt_km) == pytest.approx(0.028)


def test_ecef_and_lat_lon():
    r = np.array([[[R_EARTH_KM, 0, 0]]])
    lat, lon = geocentric_lat_lon(eci_to_ecef(r, np.array([np.pi / 2])))
    assert lat[0, 0] == pytest.approx(0) and lon[0, 0] == pytest.approx(-90)
    la, lo = break_at_antimeridian(np.zeros(3), np.array([170.0, 179.0, -179.0]))
    assert np.isnan(lo[2]) and lo.size == 4


def test_footprint_geometry():
    # Narrow cone: spherical result tends to the flat-Earth one.
    lam = footprint_half_angle(700.0, 1.0)
    assert lam * R_EARTH_KM == pytest.approx(700 * np.tan(np.deg2rad(0.5)), rel=1e-3)
    # Very wide cone: limited by the horizon.
    assert footprint_half_angle(700.0, 179.0) == pytest.approx(np.arccos(R_EARTH_KM / (R_EARTH_KM + 700)))


def test_distance_to_arc():
    a, b = unit_vectors([0, 0], [0, 10])
    p = unit_vectors([5, 0, 0], [5, 20, -3])
    d = np.rad2deg(_distance_to_arc(p, np.tile(a, (3, 1)), np.tile(b, (3, 1))))
    assert d == pytest.approx([5, 10, 3], abs=1e-9)


@pytest.mark.parametrize("chunks", [[slice(0, 400)], [slice(0, 101), slice(101, 250), slice(250, 400)]])
def test_revisit_accumulator_is_chunk_independent(chunks):
    steps = np.array([0, 1, 2, 100, 101, 300])
    acc = RevisitAccumulator(n_points=2, n_steps=400)
    for ch in chunks:
        k = steps[(steps >= ch.start) & (steps < ch.stop)]
        acc.add(np.r_[k, k], np.r_[np.zeros_like(k), np.zeros_like(k)])  # duplicates must be ignored
    gaps, points = acc.gaps()
    assert sorted(gaps) == [98, 199] and set(points) == {0}
    stats = revisit_statistics(acc, dt_h=1.0, min_gap_h=0.5)
    assert stats.coverage_pct == 50 and stats.max_h == 199 and stats.min_h == 98
    assert np.isnan(stats.point_mean_h[1])


def test_repeat_ground_track_altitude_closes_the_cycle():
    from ephemeris import EARTH_ROTATION_RATE
    from propagation import repeat_ground_track_altitude

    hp = repeat_ground_track_altitude(233, 16, 98.2)
    assert 690 < hp < 710
    mean_dot, raan_dot, argp_dot = (x[0] for x in secular_rates(Constellation(1, 1, 0, hp, 98.2).elements(), True))
    assert 233 * 2 * np.pi / (mean_dot + argp_dot) == pytest.approx(16 * 2 * np.pi / (EARTH_ROTATION_RATE - raan_dot))


def test_raan_for_ltan_near_march_equinox():
    from ephemeris import raan_for_ltan

    # The Sun is close to the vernal equinox direction, so a noon node has RAAN ~ 0 and 18:00 ~ 90 deg.
    assert np.cos(np.deg2rad(raan_for_ltan("2026-03-20T14:46:00", 12.0))) == pytest.approx(1, abs=1e-3)
    assert raan_for_ltan("2026-03-20T14:46:00", 18.0) == pytest.approx(90, abs=0.5)


def test_optimization_survives_mostly_infeasible_trials(monkeypatch):
    """Regression: the multi-objective TPE sampler crashed when most trials were pruned."""
    import optuna

    import optimization
    from coverage import RevisitStats

    def fake_simulation(constellation, *_):
        assert constellation.apoapsis_alt_km <= optimization.MAX_ALTITUDE_KM + 1e-6
        if constellation.n_sats > 60:
            return RevisitStats(10, 100.0, 10.0, max_h=10.0, filtered_mean_h=1.0,
                                mean_wait_h=500 / constellation.n_sats)
        return RevisitStats(10, 20.0, 10.0)  # little coverage and no revisits

    class FakeTimeline:
        hours = np.array([0.0, 720.0])

    monkeypatch.setattr(optimization, "simulate_coverage", fake_simulation)
    sampler = optuna.samplers.TPESampler(n_startup_trials=30, seed=0, constraints_func=optimization.design_constraints)
    study = optuna.create_study(sampler=sampler, directions=["minimize"] * 5)
    study.optimize(lambda trial: optimization.objective(trial, None, {"summer": FakeTimeline()}), n_trials=60)
    assert len(study.trials) == 60
    assert study.best_trials
    assert all(t.params["n_planes"] * t.params["sats_per_plane"] > 60 for t in study.best_trials)


@pytest.mark.parametrize("epoch", ["2000-01-01T12:00:00", "2026-11-30T09:00:00", "2035-06-01T00:00:00"])
def test_timeline_accepts_any_epoch(epoch):
    """Regression: astropy rejected future epochs when the installed IERS tables were old."""
    from ephemeris import build_timeline

    timeline = build_timeline(epoch, 3600.0, 60.0)
    assert np.allclose(np.linalg.norm(timeline.sun_eci, axis=1), 1.0)


def test_mean_wait_prefers_evenly_spread_observations():
    """Five passes per day, clustered or spread: same mean gap, very different wait."""
    day = 240  # steps of 0.1 h
    starts = {"train": np.array([0, 2, 4, 6, 8]), "spread": np.array([0, 48, 96, 144, 192])}
    stats = {}
    for name, passes in starts.items():
        acc = RevisitAccumulator(n_points=1, n_steps=11 * day)
        k = np.r_[(passes + day * np.arange(10)[:, None]).ravel(), 10 * day]
        acc.add(k, np.zeros_like(k))
        stats[name] = revisit_statistics(acc, dt_h=0.1)
    assert stats["train"].mean_h == pytest.approx(stats["spread"].mean_h)
    assert stats["spread"].mean_wait_h == pytest.approx(4.8 / 2)
    assert stats["train"].mean_wait_h == pytest.approx((4 * 0.2**2 + 23.2**2) / (2 * 24))
    assert stats["train"].filtered_mean_h < stats["spread"].filtered_mean_h  # the thesis filter ranks them backwards


def test_objective_combines_seasons(monkeypatch):
    """The wait is averaged over the solstices; coverage and maximum gap are the worst of every epoch."""
    import optuna

    import optimization
    from coverage import RevisitStats

    results = {"summer": RevisitStats(10, 100.0, 10.0, max_h=20.0, filtered_mean_h=1.0, mean_wait_h=4.0),
               "winter": RevisitStats(10, 90.0, 10.0, max_h=25.0, filtered_mean_h=3.0, mean_wait_h=8.0),
               "may": RevisitStats(10, 100.0, 10.0, max_h=50.0, filtered_mean_h=9.0, mean_wait_h=9.0)}
    timelines = {name: SimpleNamespace(name=name, hours=np.array([0.0, 720.0])) for name in results}
    monkeypatch.setattr(optimization, "MIN_COVERAGE_PCT", 100)
    monkeypatch.setattr(optimization, "MAX_REVISIT_H", 30)
    monkeypatch.setattr(optimization, "simulate_coverage",
                        lambda c, sensor, grid, timeline, settings: results[timeline.name])
    study = optuna.create_study(directions=["minimize"] * 5)
    study.optimize(lambda trial: optimization.objective(trial, None, timelines), n_trials=1)
    trial = study.trials[0]
    assert trial.values[0] == pytest.approx(6.0)
    assert trial.user_attrs["mean_wait_winter_h"] == pytest.approx(8.0)
    assert trial.user_attrs["max_revisit_h"] == pytest.approx(50.0)
    assert trial.user_attrs["coverage_pct"] == pytest.approx(90.0)
    assert trial.user_attrs["constraints"] == pytest.approx([10.0, 20.0])  # winter coverage and May gap fail


def test_sun_direction_matches_gmat():
    """Earth-fixed Sun longitude and latitude [deg] computed by GMAT R2026a for the same instant."""
    from ephemeris import build_timeline

    timeline = build_timeline("2026-05-21T12:00:00", 60.0, 60.0)
    sun = eci_to_ecef(timeline.sun_eci[None, :, :], timeline.gmst)
    lat, lon = geocentric_lat_lon(sun)
    assert lon[0, 0] == pytest.approx(-0.846, abs=0.01)
    assert lat[0, 0] == pytest.approx(20.247, abs=0.01)

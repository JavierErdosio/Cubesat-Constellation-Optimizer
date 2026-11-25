"""Analytic orbit propagation and Earth-fixed transformations.

The two-body problem has a closed-form solution, so positions are obtained by
solving Kepler's equation instead of integrating the equations of motion
numerically. This is exact (up to round-off), independent of the time step
and lets any time window be evaluated without integrating from t = 0.
Optionally the secular J2 drift of RAAN, argument of periapsis and mean
anomaly can be added (needed, e.g., to model sun-synchronous orbits).
"""

import numpy as np

from constellation import J2_EARTH, MU_EARTH_KM3_S2, R_EARTH_KM


def solve_kepler(M, e, tol=1e-12, max_iter=30):
    """Eccentric anomaly E such that E - e sin(E) = M (Newton-Raphson, vectorised)."""
    M = np.asarray(M, dtype=float)
    e = np.broadcast_to(e, M.shape)
    E = np.where(e < 0.8, M, np.pi * np.ones_like(M))
    for _ in range(max_iter):
        dE = (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
        E -= dE
        if np.max(np.abs(dE), initial=0.0) < tol:
            break
    return E


def true_to_mean_anomaly(nu, e):
    E = 2.0 * np.arctan2(np.sqrt(1.0 - e) * np.sin(nu / 2), np.sqrt(1.0 + e) * np.cos(nu / 2))
    return E - e * np.sin(E)


def secular_rates(el, j2=False):
    """Mean motion and secular J2 rates [rad/s] of RAAN, argp and mean anomaly."""
    n = np.sqrt(MU_EARTH_KM3_S2 / el.a**3)
    if not j2:
        zero = np.zeros_like(n)
        return n, zero, zero
    p = el.a * (1.0 - el.e**2)
    k = 1.5 * n * J2_EARTH * (R_EARTH_KM / p) ** 2
    ci = np.cos(el.inc)
    raan_dot = -k * ci
    argp_dot = 0.5 * k * (5.0 * ci**2 - 1.0)
    mean_dot = n + 0.5 * k * np.sqrt(1.0 - el.e**2) * (3.0 * ci**2 - 1.0)
    return mean_dot, raan_dot, argp_dot


def repeat_ground_track_altitude(revolutions, days, inclination_deg, eccentricity=0.0, j2=True):
    """Periapsis altitude [km] whose ground track repeats after ``revolutions`` in ``days`` nodal days."""
    from scipy.optimize import brentq

    from constellation import Constellation
    from ephemeris import EARTH_ROTATION_RATE

    def mismatch(hp):
        el = Constellation(1, 1, eccentricity, hp, inclination_deg).elements()
        mean_dot, raan_dot, argp_dot = (x[0] for x in secular_rates(el, j2))
        nodal_period = 2 * np.pi / (mean_dot + argp_dot)
        nodal_day = 2 * np.pi / (EARTH_ROTATION_RATE - raan_dot)
        return revolutions * nodal_period - days * nodal_day

    return brentq(mismatch, 100.0, 40000.0)


def propagate(el, t_s, j2=False):
    """ECI position [km] of every satellite at times ``t_s`` [s]; shape (n_sat, n_t, 3)."""
    def col(x):  # per-satellite values as a column, to broadcast against time (row)
        return np.asarray(x, dtype=float)[:, None]

    t = np.asarray(t_s, dtype=float)[None, :]
    e = col(el.e)
    mean_dot, raan_dot, argp_dot = (col(x) for x in secular_rates(el, j2))

    M = col(true_to_mean_anomaly(el.nu0, el.e)) + mean_dot * t
    E = solve_kepler(np.mod(M, 2 * np.pi), e * np.ones_like(M))
    nu = 2.0 * np.arctan2(np.sqrt(1.0 + e) * np.sin(E / 2), np.sqrt(1.0 - e) * np.cos(E / 2))
    r = col(el.a) * (1.0 - e * np.cos(E))

    raan = col(el.raan) + raan_dot * t
    u_arg = col(el.argp) + argp_dot * t + nu  # argument of latitude
    inc = col(el.inc)
    cO, sO, cu, su, ci = np.cos(raan), np.sin(raan), np.cos(u_arg), np.sin(u_arg), np.cos(inc)
    return np.stack(
        (
            r * (cO * cu - sO * su * ci),
            r * (sO * cu + cO * su * ci),
            r * su * np.sin(inc) * np.ones_like(cu),
        ),
        axis=-1,
    )


def eci_to_ecef(r_eci, theta):
    """Rotate ECI vectors (..., n_t, 3) about Z by the Greenwich sidereal angle ``theta`` (n_t,)."""
    c, s = np.cos(theta), np.sin(theta)
    x, y, z = r_eci[..., 0], r_eci[..., 1], r_eci[..., 2]
    return np.stack((c * x + s * y, -s * x + c * y, z), axis=-1)


def geocentric_lat_lon(r):
    """Geocentric latitude and longitude [deg] of vectors (..., 3) on a spherical Earth."""
    norm = np.linalg.norm(r, axis=-1)
    lat = np.rad2deg(np.arcsin(r[..., 2] / norm))
    lon = np.rad2deg(np.arctan2(r[..., 1], r[..., 0]))
    return lat, lon

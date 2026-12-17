"""Grid-point coverage and revisit-time analysis over a territory.

The territory is discretised into a regular grid in a projected CRS (metres),
but every distance test is done on the unit sphere (great-circle angles), so
the result does not depend on the distortion of the chosen projection.
"""

from dataclasses import dataclass

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import shapely
from pyproj import Transformer
from scipy.spatial import cKDTree

from constellation import R_EARTH_KM


def unit_vectors(lat_deg, lon_deg):
    lat, lon = np.deg2rad(lat_deg), np.deg2rad(lon_deg)
    return np.column_stack((np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)))


def chord(angle):
    """Chord length on the unit sphere subtending a central ``angle`` [rad]."""
    return 2.0 * np.sin(0.5 * np.minimum(angle, np.pi))


@dataclass
class TerritoryGrid:
    territory: gpd.GeoDataFrame  # territory polygon(s) in the projected CRS
    xy: np.ndarray  # grid points in the projected CRS [m], shape (N, 2)
    lonlat: np.ndarray  # grid points in WGS84 [deg], shape (N, 2)
    unit: np.ndarray  # grid points as unit vectors (Earth-fixed), shape (N, 3)
    center: np.ndarray  # unit vector of the grid centroid
    radius: float  # angular radius [rad] of the smallest cap around ``center`` holding the grid
    tree: cKDTree

    @classmethod
    def from_geojson(cls, path, spacing_m, epsg):
        territory = gpd.read_file(path).to_crs(epsg=epsg)
        xmin, ymin, xmax, ymax = territory.total_bounds
        xx, yy = np.meshgrid(np.arange(xmin, xmax, spacing_m), np.arange(ymin, ymax, spacing_m))
        xx, yy = xx.ravel(), yy.ravel()
        inside = shapely.contains_xy(territory.union_all(), xx, yy)
        if not inside.any():
            raise ValueError("No grid point falls inside the territory; reduce the grid spacing.")
        xy = np.column_stack((xx[inside], yy[inside]))

        to_wgs84 = Transformer.from_crs(territory.crs, "EPSG:4326", always_xy=True)
        lon, lat = to_wgs84.transform(xy[:, 0], xy[:, 1])
        unit = unit_vectors(lat, lon)
        center = unit.mean(axis=0)
        center /= np.linalg.norm(center)
        radius = float(np.arccos(np.clip(unit @ center, -1.0, 1.0)).max())
        return cls(territory, xy, np.column_stack((lon, lat)), unit, center, radius, cKDTree(unit))

    def __len__(self):
        return len(self.xy)


def footprint_half_angle(altitude_km, fov_deg):
    """Earth-central half-angle [rad] of the footprint of a nadir cone of aperture ``fov_deg``.

    Spherical-Earth geometry; the footprint is limited by the horizon when the
    cone does not intersect the Earth completely.
    """
    eta = np.deg2rad(fov_deg) / 2
    ratio = (R_EARTH_KM + altitude_km) / R_EARTH_KM
    sin_off_nadir = ratio * np.sin(eta)
    horizon = np.arccos(1.0 / ratio)
    return np.where(sin_off_nadir < 1.0, np.arcsin(np.minimum(sin_off_nadir, 1.0)) - eta, horizon)


def _flatten_queries(lists):
    lengths = np.fromiter((len(x) for x in lists), dtype=np.int64, count=len(lists))
    if lengths.sum() == 0:
        return np.empty(0, np.int64), np.empty(0, np.int64)
    return np.repeat(np.arange(len(lists)), lengths), np.concatenate(lists).astype(np.int64)


def _angle(a, b):
    return np.arccos(np.clip(np.einsum("ij,ij->i", a, b), -1.0, 1.0))


def _distance_to_arc(p, a, b):
    """Angular distance from points ``p`` to the great-circle arcs a->b (all unit vectors)."""
    n = np.cross(a, b)
    n_norm = np.linalg.norm(n, axis=1, keepdims=True)
    to_ends = np.minimum(_angle(p, a), _angle(p, b))
    degenerate = n_norm[:, 0] < 1e-12
    n = n / np.where(degenerate[:, None], 1.0, n_norm)
    to_circle = np.arcsin(np.clip(np.abs(np.einsum("ij,ij->i", p, n)), 0.0, 1.0))
    between = (np.einsum("ij,ij->i", np.cross(a, p), n) >= 0) & (np.einsum("ij,ij->i", np.cross(p, b), n) >= 0)
    return np.where(between & ~degenerate, to_circle, to_ends)


def satellite_accesses(u_sat, half_angle, usable, grid, swath_model="strip", last_is_final=True):
    """Grid points seen by one satellite.

    u_sat: sub-satellite unit vectors (n, 3) in the Earth-fixed frame.
    half_angle: footprint half-angle [rad] per sample.
    usable: samples where the sensor may acquire (Sun and proximity filters).
    swath_model:
        "strip"    - the footprint is swept between consecutive samples (push-broom
                     swath); results do not depend on the time step.
        "snapshot" - only the instantaneous footprint at each sample is used.
    Returns (k, p): local sample index and covered grid-point index.
    """
    if swath_model == "snapshot":
        k = np.flatnonzero(usable if last_is_final else usable[:-1])
        if k.size == 0:
            return k, k
        lists = grid.tree.query_ball_point(u_sat[k], r=chord(half_angle[k]))
        seg, p = _flatten_queries(lists)
        return k[seg], p

    if swath_model != "strip":
        raise ValueError(f"Unknown swath model: {swath_model!r}")
    k = np.flatnonzero(usable[:-1])
    if k.size == 0:
        return k, k
    a, b = u_sat[k], u_sat[k + 1]
    mid = a + b
    mid /= np.linalg.norm(mid, axis=1, keepdims=True)
    lam = 0.5 * (half_angle[k] + half_angle[k + 1])
    lists = grid.tree.query_ball_point(mid, r=chord(lam + 0.5 * _angle(a, b)))
    seg, p = _flatten_queries(lists)
    hit = _distance_to_arc(grid.unit[p], a[seg], b[seg]) <= lam[seg]
    return k[seg[hit]], p[hit]


class RevisitAccumulator:
    """Incremental revisit-gap bookkeeping; feed time chunks in chronological order."""

    def __init__(self, n_points, n_steps):
        self.n_points = n_points
        self.n_steps = n_steps
        self.last_seen = np.full(n_points, -1, dtype=np.int64)
        self.max_simultaneous = 0
        self._gap_steps = []
        self._gap_points = []

    def add(self, k, p):
        """Register accesses (global step ``k``, grid point ``p``) from every satellite."""
        if k.size == 0:
            return
        key = np.unique(p.astype(np.int64) * self.n_steps + k)  # also removes multi-satellite duplicates
        p, k = np.divmod(key, self.n_steps)
        self.max_simultaneous = max(self.max_simultaneous, np.bincount(k - k.min()).max())

        first = np.r_[True, p[1:] != p[:-1]]
        prev = np.r_[-1, k[:-1]]
        prev[first] = self.last_seen[p[first]]
        gap = k - prev
        new_gap = (prev >= 0) & (gap > 1)  # consecutive steps belong to the same pass
        self._gap_steps.append(gap[new_gap].astype(np.int32))
        self._gap_points.append(p[new_gap].astype(np.int32))

        last = np.r_[p[1:] != p[:-1], True]
        self.last_seen[p[last]] = k[last]

    @property
    def observed(self):
        return self.last_seen >= 0

    def gaps(self):
        if not self._gap_steps:
            return np.empty(0, np.int32), np.empty(0, np.int32)
        return np.concatenate(self._gap_steps), np.concatenate(self._gap_points)


@dataclass
class RevisitStats:
    n_points: int
    coverage_pct: float  # grid points observed at least once
    max_simultaneous_pct: float  # largest fraction of the grid covered in one time step
    max_h: float = np.nan
    median_h: float = np.nan
    mean_h: float = np.nan
    filtered_mean_h: float = np.nan  # mean after the interquartile-range filter
    min_h: float = np.nan
    mean_wait_h: float = np.nan  # expected time until the next observation from a random instant
    point_max_h: np.ndarray = None
    point_mean_h: np.ndarray = None  # per-point filtered mean
    point_min_h: np.ndarray = None

    @property
    def has_revisits(self):
        return bool(np.isfinite(self.filtered_mean_h))

    def report(self):
        print("Maximum simultaneous coverage: %.3f %%" % self.max_simultaneous_pct)
        missed = self.n_points - round(self.coverage_pct * self.n_points / 100)
        if missed > 0:
            print("[WARN] %i points observed and %i missed during the simulated time (%.2f %% coverage)"
                  % (self.n_points - missed, missed, self.coverage_pct))
        if not self.has_revisits:
            print("No revisits detected")
            return
        print("Max revisit time (observed area): %.2f hours" % self.max_h)
        print("Median revisit time (observed area): %.2f hours" % self.median_h)
        print("Mean revisit time (observed area): %.2f hours" % self.mean_h)
        print("Filtered mean revisit time (observed area): %.2f hours" % self.filtered_mean_h)
        print("Min revisit time (observed area): %.2f hours" % self.min_h)
        print("Mean wait for the next observation (observed area): %.2f hours" % self.mean_wait_h)


def revisit_statistics(acc, dt_h, min_gap_h=0.033, iqr_factor=0.5):
    """Revisit statistics; gaps shorter than ``min_gap_h`` are treated as the same pass.

    Outliers are removed from the mean with the interquartile-range rule
    (thesis Eq. 3.7): [Q1 - f IQR, Q3 + f IQR], lower bound clipped at 0.

    The mean wait is sum(g^2) / (2 sum(g)) over every gap g: a random instant falls
    in a gap with probability proportional to g and then waits g / 2 on average.
    Unlike the filtered mean, it penalises satellites that pass close together and
    then leave a long gap. Points without revisits have no gaps, so it must be read
    together with the coverage percentage.
    """
    n = acc.n_points
    stats = RevisitStats(n, 100.0 * acc.observed.sum() / n, 100.0 * acc.max_simultaneous / n)
    steps, points = acc.gaps()
    gaps = steps * dt_h
    keep = gaps > min_gap_h
    gaps, points = gaps[keep], points[keep]
    if gaps.size == 0:
        return stats

    q1, q3 = np.quantile(gaps, [0.25, 0.75])
    lower = max(0.0, q1 - iqr_factor * (q3 - q1))
    upper = q3 + iqr_factor * (q3 - q1)
    inlier = (gaps >= lower) & (gaps <= upper)

    stats.max_h = gaps.max()
    stats.median_h = np.median(gaps)
    stats.mean_h = gaps.mean()
    stats.filtered_mean_h = gaps[inlier].mean()
    stats.min_h = gaps.min()
    stats.mean_wait_h = (gaps**2).sum() / (2.0 * gaps.sum())

    stats.point_max_h = np.full(n, np.nan)
    stats.point_min_h = np.full(n, np.nan)
    np.fmax.at(stats.point_max_h, points, gaps)
    np.fmin.at(stats.point_min_h, points, gaps)
    count = np.bincount(points[inlier], minlength=n)
    total = np.bincount(points[inlier], weights=gaps[inlier], minlength=n)
    with np.errstate(invalid="ignore", divide="ignore"):
        stats.point_mean_h = np.where(count > 0, total / count, np.nan)
    return stats


def plot_revisit_heatmaps(grid, stats, prefix="Heatmap", show=False, dpi=500):
    """Save mean / max / min revisit-time heatmaps as ``<prefix><kind>.jpg``."""
    if not stats.has_revisits:
        return
    points = gpd.GeoSeries(gpd.points_from_xy(grid.xy[:, 0], grid.xy[:, 1]), crs=grid.territory.crs)
    for kind, values in (("mean", stats.point_mean_h), ("max", stats.point_max_h), ("min", stats.point_min_h)):
        fig, ax = plt.subplots(figsize=(8, 12))
        grid.territory.plot(ax=ax, edgecolor="black", facecolor="none")
        gpd.GeoDataFrame({"value": values}, geometry=points).plot(
            ax=ax, column="value", cmap="magma_r", alpha=0.9, legend=True,
            legend_kwds={"label": f"{kind.capitalize()} revisit time (hours)",
                         "orientation": "vertical", "shrink": 0.8, "pad": 0.05},
            missing_kwds={"color": "lightgrey"},
        )
        ax.set_axis_off()
        fig.savefig(f"{prefix}{kind}.jpg", dpi=dpi, bbox_inches="tight")
        if show:
            plt.show()
        plt.close(fig)

"""Compare the simulator with GMAT (General Mission Analysis Tool, NASA).

GMAT propagates the satellites and reports their Earth-fixed positions and the Sun
position. The coverage is then computed here with a geometry that shares no code
with the simulator: the real sensor cone intersected with the WGS84 ellipsoid.

Cases:
    design      25-satellite constellation over mainland Argentina for 30 days, with J2
                only and with a full force model (about 15 and 25 minutes of GMAT run time)
    contacts    passes of the same satellites over six cities, found by GMAT's ContactLocator
    latitude50  the only STK case of validate_stk.py that does not match (about 1 minute)

Usage:
    python validation/validate_gmat.py latitude50 --gmat C:/path/to/gmat-win-R2026a
    python validation/validate_gmat.py design contacts --gmat C:/path/to/gmat-win-R2026a
    python validation/validate_gmat.py design --gmat ... --reuse   # GMAT output already computed

The GMAT scripts are written to validation/gmat and can also be opened in the GMAT
interface. Their reports are saved in the ``output`` folder of GMAT.
"""

import argparse
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import erfa
import numpy as np
from astropy.time import Time
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from constellation import R_EARTH_KM, Constellation  # noqa: E402
from coverage import TerritoryGrid  # noqa: E402
from ephemeris import SIDEREAL_DAY_S, build_timeline  # noqa: E402
from propagation import eci_to_ecef, propagate, true_to_mean_anomaly  # noqa: E402
from simulation import Sensor, SimulationSettings, make_timeline, simulate_coverage  # noqa: E402

SCRIPT_DIR = ROOT / "validation" / "gmat"
REPORT_STEP_S = 60

# 25-satellite design over mainland Argentina
DESIGN = Constellation(n_planes=5, sats_per_plane=5, eccentricity=0.022, periapsis_alt_km=1100,
                       inclination_deg=88.5, arg_periapsis_deg=90, phasing_arc_deg=355)
DESIGN_EPOCH = "2026-05-21T12:00:00"
DESIGN_DAYS = 30
SENSOR = Sensor(fov_deg=20.6, passive=True)
MAX_REVISIT_H = 30
# 6U CubeSat, only used by the full force model
PHYSICAL_PROPERTIES = {"DryMass": 10, "Cd": 2.2, "DragArea": 0.06, "Cr": 1.8, "SRPArea": 0.06}

CITIES = {"Jujuy": (-24.19, -65.30), "Posadas": (-27.37, -55.90), "BuenosAires": (-34.60, -58.38),
          "Neuquen": (-38.95, -68.06), "RioGallegos": (-51.62, -69.22), "Ushuaia": (-54.80, -68.30)}
CITY_MIN_ELEVATION_DEG = 77.4  # elevation at the edge of the footprint of SENSOR

LAT50_ORBIT = Constellation(1, 1, 0.0, 500, 97.41)
LAT50_EPOCH = "2026-03-20T12:00:00"
LAT50_DAYS = 60

WGS84_F = 1 / 298.257223563
WGS84_E2 = WGS84_F * (2 - WGS84_F)


# --- GMAT scripts -----------------------------------------------------------

def rotation(axis, angle):
    c, s = np.cos(angle), np.sin(angle)
    if axis == "x":
        return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def angles_in_j2000(inc, raan, argp, epoch):
    """Orbit angles [rad] referred to J2000, as GMAT expects, from angles referred to the equinox of date."""
    tt = Time(epoch, scale="utc").tt
    precession = erfa.bp06(tt.jd1, tt.jd2)[2]  # GCRS -> mean equator and equinox of date
    m = precession.T @ rotation("z", raan) @ rotation("x", inc) @ rotation("z", argp)
    return np.arccos(m[2, 2]), np.arctan2(m[0, 2], -m[1, 2]), np.arctan2(m[2, 0], m[2, 1])


def spacecraft_script(constellation, epoch, min_eccentricity=1e-5):
    """One GMAT spacecraft (S0, S1...) per satellite, defined by its mean elements (short-period J2 removed)."""
    el = constellation.elements()
    mean_anomaly = true_to_mean_anomaly(el.nu0, el.e)
    gmat_epoch = datetime.fromisoformat(epoch).strftime("%d %b %Y %H:%M:%S.000")
    lines = []
    for k in range(len(el)):
        inc, raan, argp = np.degrees(angles_in_j2000(el.inc[k], el.raan[k], el.argp[k], epoch))
        fields = {
            "DateFormat": "UTCGregorian", "Epoch": f"'{gmat_epoch}'", "CoordinateSystem": "EarthMJ2000Eq",
            "DisplayStateType": "BrouwerMeanShort",
            "BrouwerShortSMA": f"{el.a[k]:.9f}",
            "BrouwerShortECC": f"{max(el.e[k], min_eccentricity):.9f}",
            "BrouwerShortINC": f"{inc:.10f}",
            "BrouwerShortRAAN": f"{raan % 360:.10f}",
            "BrouwerShortAOP": f"{argp % 360:.10f}",
            "BrouwerShortMA": f"{np.degrees(mean_anomaly[k]) % 360:.10f}",
            **PHYSICAL_PROPERTIES,
        }
        lines.append(f"Create Spacecraft S{k};")
        lines += [f"S{k}.{name} = {value};" for name, value in fields.items()]
    return lines


def propagator_script(full_model):
    lines = ["Create ForceModel FM;", "FM.CentralBody = Earth;", "FM.PrimaryBodies = {Earth};",
             "FM.GravityField.Earth.PotentialFile = 'JGM3.cof';"]
    if full_model:
        lines += ["FM.GravityField.Earth.Degree = 20;", "FM.GravityField.Earth.Order = 20;",
                  "FM.PointMasses = {Sun, Luna};", "FM.SRP = On;", "FM.Drag.AtmosphereModel = MSISE90;"]
    else:
        lines += ["FM.GravityField.Earth.Degree = 2;", "FM.GravityField.Earth.Order = 0;",
                  "FM.Drag = None;", "FM.SRP = Off;"]
    return lines + ["Create Propagator P;", "P.FM = FM;", "P.Type = RungeKutta89;", "P.InitialStepSize = 60;",
                    "P.Accuracy = 1e-11;", "P.MinStep = 0.001;", "P.MaxStep = 300;"]


def station_script(name, lat_deg, lon_deg, min_elevation_deg):
    fields = {"CentralBody": "Earth", "StateType": "Spherical", "HorizonReference": "Ellipsoid",
              "Location1": lat_deg, "Location2": lon_deg % 360, "Location3": 0,
              "MinimumElevationAngle": min_elevation_deg}
    return [f"Create GroundStation {name};"] + [f"{name}.{field} = {value};" for field, value in fields.items()]


def contact_script(satellite, stations, filename, step_s):
    name = f"Contacts{satellite}"
    fields = {"Target": satellite, "Filename": f"'{filename}'", "Observers": "{" + ", ".join(stations) + "}",
              "StepSize": step_s, "UseLightTimeDelay": "false", "UseStellarAberration": "false"}
    return [f"Create ContactLocator {name};"] + [f"{name}.{field} = {value};" for field, value in fields.items()]


def design_script(full_model, days, report):
    names = [f"S{k}" for k in range(DESIGN.n_sats)]
    columns = " ".join(["S0.UTCModJulian"] + [f"{body}.EarthFixed.{x}" for body in names + ["Sun"] for x in "XYZ"])
    return (spacecraft_script(DESIGN, DESIGN_EPOCH) + propagator_script(full_model)
            + ["Create ReportFile R;", f"R.Filename = '{report}';", "R.Precision = 13;", "R.WriteHeaders = false;",
               "R.ColumnWidth = 22;", "BeginMissionSequence;", f"Report R {columns};",
               f"While S0.ElapsedDays < {days - 1e-6}",
               f"   Propagate Synchronized P({', '.join(names)}) {{S0.ElapsedSecs = {REPORT_STEP_S}}};",
               f"   Report R {columns};", "EndWhile;"])


def contacts_script(days, reports):
    names = [f"S{k}" for k in range(DESIGN.n_sats)]
    lines = spacecraft_script(DESIGN, DESIGN_EPOCH) + propagator_script(full_model=False)
    for city, (lat, lon) in CITIES.items():
        lines += station_script(city, lat, lon, CITY_MIN_ELEVATION_DEG)
    for name, report in zip(names, reports):
        lines += contact_script(name, CITIES, report, step_s=20)
    return lines + ["BeginMissionSequence;",
                    f"Propagate Synchronized P({', '.join(names)}) {{S0.ElapsedDays = {days}}};"]


def latitude50_script(days, report):
    stations = {f"G{k}": lon for k, lon in enumerate(range(-180, 180, 5))}
    lines = spacecraft_script(LAT50_ORBIT, LAT50_EPOCH) + propagator_script(full_model=False)
    for name, lon in stations.items():
        lines += station_script(name, 50, lon, 30)
    return lines + contact_script("S0", stations, report, step_s=60) + [
        "BeginMissionSequence;", f"Propagate P(S0) {{S0.ElapsedDays = {days}}};"]


def run_gmat(gmat_dir, name, lines, reports, reuse):
    """Write ``name``.script, run it and return the paths of its reports."""
    paths = [gmat_dir / "output" / report for report in reports]
    SCRIPT_DIR.mkdir(exist_ok=True)
    script = SCRIPT_DIR / f"{name}.script"
    script.write_text("\n".join(lines) + "\n", encoding="ascii")
    if reuse and all(path.exists() for path in paths):
        return paths
    print(f"Running {script.name} in GMAT...", flush=True)
    console = gmat_dir / "bin" / "GmatConsole.exe"
    result = subprocess.run([str(console), "--run", str(script)], cwd=console.parent,
                            capture_output=True, text=True, errors="replace")
    if "Mission run completed" not in result.stdout:
        raise RuntimeError(f"GMAT failed:\n{result.stdout[-3000:]}")
    return paths


# --- GMAT reports -----------------------------------------------------------

def read_ephemeris(path):
    """Earth-fixed positions [km], shape (n_t, n_sat + 1, 3); the last body is the Sun."""
    table = np.loadtxt(path)
    return table[:, 1:].reshape(len(table), -1, 3)


def read_contacts(path, epoch):
    """{station: (n, 2) array with the start and stop of every contact, in hours since ``epoch``}"""
    start = datetime.fromisoformat(epoch)
    contacts, station = {}, ""
    for line in Path(path).read_text().splitlines():
        words = line.split()
        if line.startswith("Observer:"):
            station = words[1]
            contacts[station] = []
        elif len(words) == 9 and words[0].isdigit():
            instants = [datetime.strptime(" ".join(w), "%d %b %Y %H:%M:%S.%f") for w in (words[:4], words[4:8])]
            contacts[station].append([(t - start).total_seconds() / 3600 for t in instants])
    return {name: np.array(rows).reshape(-1, 2) for name, rows in contacts.items()}


# --- Independent coverage geometry ------------------------------------------

def ellipsoid_points(lat_deg, lon_deg):
    """Earth-fixed position [km] and outward normal of points on the WGS84 ellipsoid."""
    lat, lon = np.radians(lat_deg), np.radians(lon_deg)
    normal = np.column_stack((np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)))
    n = R_EARTH_KM / np.sqrt(1 - WGS84_E2 * np.sin(lat) ** 2)
    return n[:, None] * normal * [1, 1, 1 - WGS84_E2], normal


def simulator_ephemeris(constellation, epoch, n_t):
    """Same layout as ``read_ephemeris``, with the orbits and the Sun of the simulator."""
    timeline = build_timeline(epoch, (n_t - 1) * REPORT_STEP_S, REPORT_STEP_S)
    satellites = eci_to_ecef(propagate(constellation.elements(), timeline.t_s, True), timeline.gmst)
    sun = eci_to_ecef(timeline.sun_eci[None], timeline.gmst)
    return np.concatenate((satellites, sun)).transpose(1, 0, 2)


def independent_coverage(ephemeris, grid, duration_s, step_s=5.0):
    """Coverage [%], mean gap, mean wait and maximum gap [h], and maximum gap of every grid point."""
    points, normals = ellipsoid_points(grid.lonlat[:, 1], grid.lonlat[:, 0])
    center = points.mean(axis=0) / np.linalg.norm(points.mean(axis=0))
    t_report = REPORT_STEP_S * np.arange(len(ephemeris))
    t = np.arange(0, duration_s, step_s)
    sun_at = CubicSpline(t_report, ephemeris[:, -1])
    seen = []
    for s in range(ephemeris.shape[1] - 1):
        x = CubicSpline(t_report, ephemeris[:, s])(t)
        radius = np.linalg.norm(x, axis=1)
        near = np.flatnonzero(x @ center / radius > np.cos(np.radians(25)))
        sun = sun_at(t[near])
        sun_elevation_sin = np.einsum("ij,ij->i", sun, x[near]) / np.linalg.norm(sun, axis=1) / radius[near]
        near = near[sun_elevation_sin >= np.sin(np.radians(SENSOR.min_sun_elevation_deg))]
        for k in np.array_split(near, near.size // 1500 + 1):
            line_of_sight = points[None] - x[k][:, None]
            distance = np.linalg.norm(line_of_sight, axis=2)
            off_nadir_cos = -np.einsum("ijk,ik->ij", line_of_sight, x[k] / radius[k][:, None]) / distance
            above_horizon = np.einsum("ijk,jk->ij", line_of_sight, normals) < 0
            i, p = np.nonzero((off_nadir_cos >= np.cos(np.radians(SENSOR.fov_deg / 2))) & above_horizon)
            seen.append(np.unique(p * t.size + k[i]))
    p, k = np.divmod(np.unique(np.concatenate(seen)), t.size)
    same_point = p[1:] == p[:-1]
    gaps, gap_points = np.diff(k)[same_point] * step_s / 3600, p[1:][same_point]
    revisit = gaps > SimulationSettings.min_gap_h
    gaps, gap_points = gaps[revisit], gap_points[revisit]
    point_max = np.zeros(len(points))
    np.maximum.at(point_max, gap_points, gaps)
    coverage = 100 * np.unique(p).size / len(points)
    return coverage, gaps.mean(), (gaps**2).sum() / (2 * gaps.sum()), gaps.max(), point_max


# --- Cases ------------------------------------------------------------------

def case_design(gmat_dir, reuse):
    grid = TerritoryGrid.from_geojson(ROOT / "territories" / "argentina.geojson", 40000, 5343)
    settings = SimulationSettings(duration_sidereal_days=DESIGN_DAYS, epoch=DESIGN_EPOCH)
    duration_s = settings.duration_sidereal_days * SIDEREAL_DAY_S

    ephemerides = {}
    for name, full_model in (("J2 only", False), ("full model", True)):
        label = "design_full" if full_model else "design_j2"
        report = f"{label}_ephemeris.txt"
        path, = run_gmat(gmat_dir, label, design_script(full_model, DESIGN_DAYS, report), [report], reuse)
        ephemerides[name] = read_ephemeris(path)
    reference = simulator_ephemeris(DESIGN, DESIGN_EPOCH, len(ephemerides["J2 only"]))

    print("| Orbits | Geometry | Coverage | Mean revisit | Mean wait | Maximum | Points over the limit |")
    print("|:--|:--|--:|--:|--:|--:|--:|")
    stats = simulate_coverage(DESIGN, SENSOR, grid, make_timeline(settings), settings)
    rows = [("Simulator", "Simulator", stats.coverage_pct, stats.mean_h, stats.mean_wait_h, stats.max_h,
             stats.point_max_h)]
    for name, ephemeris in [("Simulator", reference)] + [(f"GMAT, {n}", e) for n, e in ephemerides.items()]:
        rows.append((name, "Independent", *independent_coverage(ephemeris, grid, duration_s)))
    for orbits, geometry, coverage, mean, wait, maximum, point_max in rows:
        print(f"| {orbits} | {geometry} | {coverage:.2f} % | {mean:.2f} h | {wait:.2f} h | {maximum:.2f} h "
              f"| {np.sum(point_max > MAX_REVISIT_H)} |")

    for name, ephemeris in ephemerides.items():
        cosine = np.einsum("ijk,ijk->ij", ephemeris, reference) / (
            np.linalg.norm(ephemeris, axis=2) * np.linalg.norm(reference, axis=2))
        angle = np.arccos(np.clip(cosine, -1, 1))
        final_km = angle[-1, :-1] * R_EARTH_KM
        print(f"{name}: sub-satellite points {np.median(final_km):.0f} km apart after {DESIGN_DAYS} days (median), "
              f"{final_km.max():.0f} km at most; Sun direction within {np.degrees(angle[:, -1].max()):.4f} deg")


def case_contacts(gmat_dir, reuse):
    reports = [f"contacts_S{s}.txt" for s in range(DESIGN.n_sats)]
    paths = run_gmat(gmat_dir, "contacts", contacts_script(DESIGN_DAYS, reports), reports, reuse)
    ephemeris = simulator_ephemeris(DESIGN, DESIGN_EPOCH, DESIGN_DAYS * 86400 // REPORT_STEP_S + 1)
    t_report = REPORT_STEP_S * np.arange(len(ephemeris))
    t = np.arange(0, t_report[-1])  # one sample per second
    positions, normals = ellipsoid_points(*np.array(list(CITIES.values())).T)
    gmat = {city: [] for city in CITIES}
    simulator = {city: [] for city in CITIES}
    for s, path in enumerate(paths):
        contacts = read_contacts(path, DESIGN_EPOCH)
        x = CubicSpline(t_report, ephemeris[:, s])(t)
        for city, position, normal in zip(CITIES, positions, normals):
            line_of_sight = x - position
            visible = line_of_sight @ normal >= (np.sin(np.radians(CITY_MIN_ELEVATION_DEG))
                                                 * np.linalg.norm(line_of_sight, axis=1))
            edges = np.flatnonzero(np.diff(np.r_[False, visible, False]))
            simulator[city] += list(edges.reshape(-1, 2).mean(axis=1) / 3600)
            gmat[city] += list(contacts[city].mean(axis=1))
    print("| City | GMAT passes | Simulator passes | Matched (within 2 min) | Median difference |")
    print("|:--|--:|--:|--:|--:|")
    for city in CITIES:
        difference_s = np.array([np.abs(np.array(simulator[city]) - t0).min() for t0 in gmat[city]]) * 3600
        matched = difference_s < 120
        print(f"| {city} | {len(gmat[city])} | {len(simulator[city])} | {matched.sum()} "
              f"| {np.median(difference_s[matched]):.1f} s |")


def case_latitude50(gmat_dir, reuse):
    report = "latitude50_contacts.txt"
    path, = run_gmat(gmat_dir, "latitude50", latitude50_script(LAT50_DAYS, report), [report], reuse)
    longest = [(c[1:, 0] - c[:-1, 1]).max() for c in read_contacts(path, LAT50_EPOCH).values()]
    values, counts = np.unique(np.round(longest, 2), return_counts=True)
    print("Longest gap [h] at latitude 50 deg: "
          + ", ".join(f"{v:.2f} ({n} stations)" for v, n in zip(values, counts)))
    print("Simulator: 38.19 h. Published STK value: 25.23 h.")


CASES = {"design": case_design, "contacts": case_contacts, "latitude50": case_latitude50}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("cases", nargs="+", choices=list(CASES))
    parser.add_argument("--gmat", type=Path, required=True, help="GMAT folder (the one that contains bin and output)")
    parser.add_argument("--reuse", action="store_true", help="read the GMAT reports of a previous run if they exist")
    args = parser.parse_args()
    for case in args.cases:
        CASES[case](args.gmat, args.reuse)

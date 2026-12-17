"""Single-constellation analysis: revisit statistics, heatmaps, ground track and 3D animation."""

import argparse
from time import perf_counter

from constellation import Constellation, max_eccentricity
from coverage import TerritoryGrid, plot_revisit_heatmaps
from ground_track import ground_track, plot_ground_track
from orbit_animation import animate_constellation
from simulation import Sensor, SimulationSettings, make_timeline, propagate_constellation, simulate_coverage

# Example configuration: replace it with your own mission.
# Territory (WGS84 polygon)
TERRITORY_FILE = "territory.geojson"
GRID_SPACING_M = 5000  # distance between grid points
EPSG = 3857  # projected CRS used to build the grid (3857 = Web Mercator)

# Mission constraints
MAX_ALTITUDE_KM = 1500  # e.g. limited by the sensor spatial resolution

CONSTELLATION = Constellation(
    n_planes=1,
    sats_per_plane=1,
    eccentricity=0.0,
    periapsis_alt_km=720,
    inclination_deg=98.2,
    arg_periapsis_deg=90,
    phasing_arc_deg=360,  # satellites evenly spread over this arc of true anomaly
)
SENSOR = Sensor(fov_deg=90, passive=True)
SETTINGS = SimulationSettings(duration_sidereal_days=30, step_s=30)

# Visualisation
GROUND_TRACK_HOURS = 24  # length of the plotted ground track (None = the whole simulation)
ANIMATION_STRIDE = 10  # draw one of every N time samples in the 3D animation
VIDEO_FILE = None  # e.g. "satelite.mp4" to record the animation instead of showing it


def main(plots=True):
    c = CONSTELLATION
    e_max = max_eccentricity(c.periapsis_alt_km, MAX_ALTITUDE_KM)
    if c.eccentricity > e_max:
        print("[WARN] Apoapsis altitude (%.1f km) exceeds the maximum altitude (%.1f km). "
              "Maximum eccentricity = %.5f, selected eccentricity = %.5f"
              % (c.apoapsis_alt_km, MAX_ALTITUDE_KM, e_max, c.eccentricity))

    t0 = perf_counter()
    grid = TerritoryGrid.from_geojson(TERRITORY_FILE, GRID_SPACING_M, EPSG)
    timeline = make_timeline(SETTINGS)
    stats = simulate_coverage(c, SENSOR, grid, timeline, SETTINGS)
    stats.report()
    print("Elapsed time: %.3f [s]" % (perf_counter() - t0))

    plot_revisit_heatmaps(grid, stats)
    if plots:
        r_eci = propagate_constellation(c, timeline, SETTINGS.j2)
        lat, lon = ground_track(r_eci, timeline.gmst)
        labels = [f"P{p}S{s}" for p, s in zip(c.elements().plane, c.elements().slot)]
        n = None if GROUND_TRACK_HOURS is None else int(GROUND_TRACK_HOURS * 3600 / SETTINGS.step_s) + 1
        plot_ground_track(lat[:, :n], lon[:, :n], labels, planes=c.elements().plane)
        animate_constellation(r_eci, timeline, c, SENSOR.fov_deg, stride=ANIMATION_STRIDE, video=VIDEO_FILE)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-plots", action="store_true", help="skip the ground track and the 3D animation")
    main(plots=not parser.parse_args().no_plots)

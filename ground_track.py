"""2D ground-track plot over an Earth texture."""

import numpy as np
import pyvista as pv

from propagation import eci_to_ecef, geocentric_lat_lon


def ground_track(r_eci, gmst):
    """Geocentric latitude/longitude [deg] of the sub-satellite points, shape (n_sat, n_t)."""
    return geocentric_lat_lon(eci_to_ecef(r_eci, gmst))


def break_at_antimeridian(lat, lon):
    """Insert NaNs where the track wraps around +/-180 deg so lines are not drawn across the map."""
    jumps = np.flatnonzero(np.abs(np.diff(lon)) > 180) + 1
    return np.insert(lat, jumps, np.nan), np.insert(lon, jumps, np.nan)


def plot_ground_track(lat, lon, labels, texture="earth_texture.jpg", screenshot=None):
    pv.global_theme.transparent_background = True
    plotter = pv.Plotter(title="Ground Track", off_screen=screenshot is not None)
    chart = pv.Chart2D()
    chart.background_texture = pv.read_texture(texture)
    chart.x_range = [-180, 180]
    chart.y_range = [-90, 90]
    for la, lo, label in zip(lat, lon, labels):
        la, lo = break_at_antimeridian(la, lo)
        chart.line(lo, la, width=2, label=label)
    plotter.add_chart(chart)
    if screenshot:
        plotter.screenshot(screenshot, window_size=[1920, 960])
        plotter.close()
    else:
        plotter.show(window_size=[1920, 960], title="Ground Track")

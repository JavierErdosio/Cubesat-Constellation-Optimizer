"""2D ground-track plot over an Earth texture."""

import matplotlib.pyplot as plt
import numpy as np

from propagation import eci_to_ecef, geocentric_lat_lon


def ground_track(r_eci, gmst):
    """Geocentric latitude/longitude [deg] of the sub-satellite points, shape (n_sat, n_t)."""
    return geocentric_lat_lon(eci_to_ecef(r_eci, gmst))


def break_at_antimeridian(lat, lon):
    """Insert NaNs where the track wraps around +/-180 deg so lines are not drawn across the map."""
    jumps = np.flatnonzero(np.abs(np.diff(lon)) > 180) + 1
    return np.insert(lat, jumps, np.nan), np.insert(lon, jumps, np.nan)


def plot_ground_track(lat, lon, labels, planes=None, texture="earth_texture.jpg", screenshot=None):
    """Draw the tracks over an equirectangular Earth map, one colour per entry of ``planes``."""
    planes = np.arange(len(labels)) if planes is None else np.asarray(planes)
    fig, ax = plt.subplots(figsize=(16, 8), num="Ground Track")
    ax.imshow(plt.imread(texture), extent=[-180, 180, -90, 90], aspect="equal")
    for la, lo, label, plane in zip(lat, lon, labels, planes):
        la, lo = break_at_antimeridian(la, lo)
        ax.plot(lo, la, linewidth=1, color=plt.cm.tab10(int(plane) % 10), label=label)
    ax.set(xlim=(-180, 180), ylim=(-90, 90), xlabel="Longitude [deg]", ylabel="Latitude [deg]",
           xticks=range(-180, 181, 30), yticks=range(-90, 91, 30))
    ax.grid(alpha=0.4)
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=7)
    if screenshot:
        fig.savefig(screenshot, dpi=150, bbox_inches="tight")
    else:
        plt.show()
    plt.close(fig)

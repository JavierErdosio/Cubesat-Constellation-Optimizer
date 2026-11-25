"""3D animation of the constellation, its sensor cones, the rotating Earth and the Sun light."""

import numpy as np
import pyvista as pv
from pyvista import examples

from constellation import MU_EARTH_KM3_S2, R_EARTH_KM


def _earth_mesh():
    earth = pv.Sphere(radius=R_EARTH_KM, theta_resolution=120, phi_resolution=120)
    x, y, z = earth.points.T
    # Equirectangular texture: u = longitude, v = latitude, both mapped to [0, 1].
    u = 0.5 + np.arctan2(y, x) / (2 * np.pi)
    v = 0.5 + np.arcsin(np.clip(z / R_EARTH_KM, -1, 1)) / np.pi
    earth.active_texture_coordinates = np.column_stack((u, v))
    return earth


def animate_constellation(r_eci, timeline, constellation, fov_deg, stride=1, video=None,
                          video_seconds=30, texture="earth_texture.jpg", skybox=True):
    """Animate positions ``r_eci`` (n_sat, n_t, 3) in the ECI frame.

    stride: draw one of every ``stride`` time samples.
    video: output file name (e.g. "satelite.mp4") or None for an interactive window.
    """
    frames = np.arange(0, r_eci.shape[1], stride)
    hours = timeline.hours
    plotter = pv.Plotter()
    earth_actor = plotter.add_mesh(_earth_mesh(), texture=pv.read_texture(texture))
    sun_light = pv.Light(focal_point=(0, 0, 0), intensity=1.5)
    plotter.add_light(sun_light)

    if skybox:
        cubemap = examples.download_cubemap_space_16k()
        plotter.add_actor(cubemap.to_skybox())
        plotter.set_environment_texture(cubemap, is_srgb=True, resample=1 / 64)

    # One orbital period of the first satellite of each plane is enough to draw the orbit.
    period_s = 2 * np.pi * np.sqrt(constellation.semi_major_axis_km**3 / MU_EARTH_KM3_S2)
    n_period = min(r_eci.shape[1], int(np.ceil(period_s / (timeline.dt_h * 3600))) + 1)
    for plane in range(constellation.n_planes):
        first = plane * constellation.sats_per_plane
        plotter.add_mesh(pv.lines_from_points(r_eci[first, :n_period]), color="red", line_width=1)

    sat_mesh = pv.Sphere(radius=100)
    sat_actors = [plotter.add_mesh(sat_mesh, color="white", name=f"sat{s}") for s in range(r_eci.shape[0])]

    if video:
        plotter.open_movie(video, framerate=max(1, len(frames) / video_seconds), quality=10)
    plotter.show(window_size=[1920, 1080], interactive_update=True, title="Orbit Visualizer")

    for k in frames:
        earth_actor.orientation = (0.0, 0.0, np.rad2deg(timeline.gmst[k]))
        sun_light.position = tuple(1e5 * timeline.sun_eci[k])
        plotter.add_text("Time: %.3f [hours]" % hours[k], position="lower_left", font_size=20,
                         color="white", name="clock")
        for s, actor in enumerate(sat_actors):
            r = r_eci[s, k]
            actor.SetPosition(r)
            nadir = r / np.linalg.norm(r) * R_EARTH_KM
            cone = pv.Cone(center=(r + nadir) / 2, direction=r, height=np.linalg.norm(r - nadir),
                           angle=fov_deg / 2, resolution=30)
            plotter.add_mesh(cone, color="blue", opacity=0.5, name=f"cone{s}")
        if video:
            plotter.write_frame()
        else:
            plotter.update()

    plotter.close()

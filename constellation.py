"""Constellation definition: orbital elements of every satellite.

All satellites share eccentricity, periapsis altitude, inclination and argument
of periapsis. Orbital planes are evenly spaced in RAAN and, inside each plane,
satellites are evenly spaced in true anomaly over ``phasing_arc_deg``
(360 deg gives an equidistant phasing).
"""

from dataclasses import dataclass

import numpy as np
from astropy import units as u
from astropy.constants import GM_earth, R_earth

MU_EARTH_KM3_S2 = GM_earth.to_value(u.km**3 / u.s**2)
R_EARTH_KM = R_earth.to_value(u.km)
J2_EARTH = 1.08262668e-3  # EGM2008 unnormalised zonal coefficient (not provided by astropy)


@dataclass(frozen=True)
class OrbitalElements:
    """Classical elements of N satellites (angles in radians, distances in km)."""

    a: np.ndarray
    e: np.ndarray
    inc: np.ndarray
    raan: np.ndarray
    argp: np.ndarray
    nu0: np.ndarray
    plane: np.ndarray  # plane index of each satellite
    slot: np.ndarray  # position of each satellite inside its plane

    def __len__(self):
        return self.a.size

    def subset(self, idx):
        """Elements of the satellites selected by ``idx`` (index, slice or mask)."""
        return OrbitalElements(*(np.atleast_1d(getattr(self, f)[idx]) for f in self.__dataclass_fields__))


@dataclass(frozen=True)
class Constellation:
    n_planes: int
    sats_per_plane: int
    eccentricity: float
    periapsis_alt_km: float
    inclination_deg: float
    arg_periapsis_deg: float = 90.0
    phasing_arc_deg: float = 360.0
    raan_offset_deg: float = 0.0

    @property
    def n_sats(self):
        return self.n_planes * self.sats_per_plane

    @property
    def semi_major_axis_km(self):
        return (self.periapsis_alt_km + R_EARTH_KM) / (1.0 - self.eccentricity)

    @property
    def apoapsis_alt_km(self):
        return self.semi_major_axis_km * (1.0 + self.eccentricity) - R_EARTH_KM

    def elements(self):
        raan = np.deg2rad(self.raan_offset_deg) + 2 * np.pi * np.arange(self.n_planes) / self.n_planes
        nu0 = np.deg2rad(self.phasing_arc_deg) * np.arange(self.sats_per_plane) / self.sats_per_plane
        plane, slot = np.meshgrid(np.arange(self.n_planes), np.arange(self.sats_per_plane), indexing="ij")
        plane, slot = plane.ravel(), slot.ravel()
        ones = np.ones(self.n_sats)
        return OrbitalElements(
            a=self.semi_major_axis_km * ones,
            e=self.eccentricity * ones,
            inc=np.deg2rad(self.inclination_deg) * ones,
            raan=raan[plane],
            argp=np.deg2rad(self.arg_periapsis_deg) * ones,
            nu0=nu0[slot],
            plane=plane,
            slot=slot,
        )


def max_eccentricity(periapsis_alt_km, max_alt_km):
    """Largest eccentricity whose apoapsis stays below ``max_alt_km``."""
    rp = periapsis_alt_km + R_EARTH_KM
    ra = max_alt_km + R_EARTH_KM
    return (ra - rp) / (ra + rp)

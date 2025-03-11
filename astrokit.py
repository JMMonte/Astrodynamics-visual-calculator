"""
Custom module for orbital mechanics calculations.
Provides similar functionality to poliastro using Skyfield and NumPy/SciPy.
"""

# pylint: disable=invalid-name,protected-access,import-outside-toplevel,undefined-loop-variable
# pylint: disable=redefined-outer-name
# ruff: noqa: F841, B007

import numpy as np
from scipy.optimize import root, minimize
from astropy import units as u
from astropy.time import Time
from skyfield.api import load
import matplotlib.pyplot as plt

# Define gravitational parameters (GM) manually since they might not be available in all skyfield versions
# Values in m^3/s^2
GM_SUN = 1.32712440018e20  # Sun's gravitational parameter
GM_EARTH = 3.986004418e14  # Earth's gravitational parameter

# Gravitational constant (G) in m^3 kg^-1 s^-2
G = 6.67430e-11

# Load necessary data files
ts = load.timescale()


# Celestial body constants
class CelestialBody:
    """
    A class representing celestial bodies with their physical properties.
    This is a simplified replacement for poliastro's Body objects.
    """

    def __init__(self, name, mass, radius, k=None):
        self.name = name
        self.mass = mass
        self.radius = radius * u.km
        # Gravitational parameter (GM)
        if k is None:
            self.k = G * mass
        else:
            self.k = k
        self.R = radius * u.km


# Create celestial bodies similar to poliastro's
# Gravitational constant
G = 6.67430e-11 * u.m**3 / (u.kg * u.s**2)

# Define bodies with approximate values
Sun = CelestialBody("Sun", 1.989e30 * u.kg, 695700.0, k=GM_SUN * u.m**3 / u.s**2)
Earth = CelestialBody("Earth", 5.972e24 * u.kg, 6378.137, k=GM_EARTH * u.m**3 / u.s**2)
Moon = CelestialBody("Moon", 7.34767309e22 * u.kg, 1737.1, k=4902.8e9 * u.m**3 / u.s**2)
Mars = CelestialBody("Mars", 6.4171e23 * u.kg, 3396.2, k=4.282837e13 * u.m**3 / u.s**2)
Mercury = CelestialBody(
    "Mercury", 3.3011e23 * u.kg, 2439.7, k=2.2032e13 * u.m**3 / u.s**2
)
Venus = CelestialBody("Venus", 4.8675e24 * u.kg, 6051.8, k=3.24859e14 * u.m**3 / u.s**2)
Jupiter = CelestialBody(
    "Jupiter", 1.8982e27 * u.kg, 71492.0, k=1.26686534e17 * u.m**3 / u.s**2
)
Saturn = CelestialBody(
    "Saturn", 5.6834e26 * u.kg, 60268.0, k=3.7931187e16 * u.m**3 / u.s**2
)
Uranus = CelestialBody(
    "Uranus", 8.6810e25 * u.kg, 25559.0, k=5.793939e15 * u.m**3 / u.s**2
)
Neptune = CelestialBody(
    "Neptune", 1.0243e26 * u.kg, 24764.0, k=6.836529e15 * u.m**3 / u.s**2
)
Pluto = CelestialBody("Pluto", 1.303e22 * u.kg, 1188.3, k=8.71e11 * u.m**3 / u.s**2)

# Create a dictionary of bodies for easy access
BODIES = {
    "Sun": Sun,
    "Earth": Earth,
    "Moon": Moon,
    "Mars": Mars,
    "Mercury": Mercury,
    "Venus": Venus,
    "Jupiter": Jupiter,
    "Saturn": Saturn,
    "Uranus": Uranus,
    "Neptune": Neptune,
    "Pluto": Pluto,
}


def _ensure_unit(value, unit_type):
    """Helper function to ensure a value has the proper units.

    Parameters
    ----------
    value : object
        Value to convert
    unit_type : astropy.units.Unit
        Unit type to convert to

    Returns
    -------
    astropy.units.Quantity
        Value with proper units
    """
    # If it's already a Quantity, convert to the desired unit
    if hasattr(value, "unit"):
        return value.to(unit_type)

    # Handle string with potential locale-specific decimal
    if isinstance(value, str):
        try:
            value = float(value.replace(",", "."))
        except ValueError:
            # Return original if conversion fails
            pass

    # Convert to desired unit
    return value * unit_type


class Orbit:
    """
    Replacement for poliastro's Orbit class using Skyfield and NumPy/SciPy.

    This class represents a Keplerian orbit and provides methods to
    compute positions, velocities, and perform orbital maneuvers.
    """

    def __init__(self, attractor, a, ecc, inc, raan, argp, nu, epoch=None):
        """Initialize an orbit with Keplerian elements"""
        self.attractor = attractor

        # Apply proper units to orbital elements
        self.a = _ensure_unit(a, u.km)
        self.ecc = _ensure_unit(ecc, u.one)
        self.inc = _ensure_unit(inc, u.deg)
        self.raan = _ensure_unit(raan, u.deg)
        self.argp = _ensure_unit(argp, u.deg)
        self.nu = _ensure_unit(nu, u.deg)

        # Set epoch
        if epoch is None:
            # Use current time if no epoch provided
            self.epoch = Time.now()
        else:
            self.epoch = epoch if isinstance(epoch, Time) else Time(epoch)

        # Calculate position and velocity vectors
        self.r, self.v = self._compute_rv()

    @property
    def period(self):
        """Calculate the orbital period using Kepler's third law."""
        # For elliptical orbits
        if isinstance(self.a, u.Quantity):
            a_value = self.a.to(u.m).value
        else:
            a_value = self.a * 1000  # Convert km to m

        # Get gravitational parameter
        if hasattr(self.attractor.k, "to"):
            k = self.attractor.k.to(u.m**3 / u.s**2).value
        else:
            k = self.attractor.k

        # Calculate period using Kepler's third law: T^2 = (4*pi^2/GM) * a^3
        period_seconds = 2 * np.pi * np.sqrt(a_value**3 / k)
        return period_seconds * u.s

    @property
    def energy(self):
        """Calculate the specific orbital energy (energy per unit mass).

        Returns
        -------
        ~astropy.units.Quantity
            Specific orbital energy (J/kg)
        """
        # Get gravitational parameter in m^3/s^2
        k = self.attractor.k.to(u.m**3 / u.s**2)

        # Convert semi-major axis to meters
        a = self.a.to(u.m)

        # Calculate specific orbital energy: -k/(2a)
        return -k / (2 * a)

    @classmethod
    def from_classical(cls, attractor, a, ecc, inc, raan, argp, nu, epoch=None):
        """Create an orbit from classical orbital elements"""
        return cls(attractor, a, ecc, inc, raan, argp, nu, epoch)

    @classmethod
    def from_vectors(cls, attractor, r, v, epoch=None):
        """Create an orbit from position and velocity vectors.

        Parameters
        ----------
        attractor : CelestialBody
            Central body of the orbit
        r : ~astropy.units.Quantity
            Position vector
        v : ~astropy.units.Quantity
            Velocity vector
        epoch : ~astropy.time.Time, optional
            Epoch of the orbit, default to now

        Returns
        -------
        Orbit
            New orbit
        """
        k = attractor.k.value

        # Compute classical orbital elements from r and v
        a, ecc, inc, raan, argp, nu = _compute_elements_from_rv(r.value, v.value, k)

        # Return a new orbit with these elements
        return cls(attractor, a, ecc, inc, raan, argp, nu, epoch)

    def _compute_rv(self):
        """Compute position and velocity vectors from orbital elements"""
        # Convert angles to radians if they're given in degrees
        inc_rad = self.inc.to(u.rad).value if hasattr(self.inc, "to") else self.inc
        raan_rad = self.raan.to(u.rad).value if hasattr(self.raan, "to") else self.raan
        argp_rad = self.argp.to(u.rad).value if hasattr(self.argp, "to") else self.argp
        nu_rad = self.nu.to(u.rad).value if hasattr(self.nu, "to") else self.nu

        # Extract values from quantities with units
        a_val = self.a.to(u.km).value if hasattr(self.a, "to") else self.a
        ecc_val = self.ecc.value if hasattr(self.ecc, "value") else self.ecc

        # Calculate semi-latus rectum (p)
        p_val = a_val * (1 - ecc_val**2)

        # Get gravitational parameter (k)
        k_val = (
            self.attractor.k.to(u.km**3 / u.s**2).value
            if hasattr(self.attractor.k, "to")
            else self.attractor.k
        )

        # Position in perifocal reference frame
        r_pqw = np.array(
            [
                p_val * np.cos(nu_rad) / (1 + ecc_val * np.cos(nu_rad)),
                p_val * np.sin(nu_rad) / (1 + ecc_val * np.cos(nu_rad)),
                0,
            ]
        )

        # Calculate the velocity in the perifocal reference frame
        v_pqw = np.array(
            [
                -np.sqrt(k_val / p_val) * np.sin(nu_rad),
                np.sqrt(k_val / p_val) * (ecc_val + np.cos(nu_rad)),
                0,
            ]
        )

        # Rotation matrix from perifocal to inertial frame
        cos_raan, sin_raan = np.cos(raan_rad), np.sin(raan_rad)
        cos_inc, sin_inc = np.cos(inc_rad), np.sin(inc_rad)
        cos_argp, sin_argp = np.cos(argp_rad), np.sin(argp_rad)

        R = np.zeros((3, 3))
        R[0, 0] = cos_raan * cos_argp - sin_raan * sin_argp * cos_inc
        R[0, 1] = -cos_raan * sin_argp - sin_raan * cos_argp * cos_inc
        R[0, 2] = sin_raan * sin_inc
        R[1, 0] = sin_raan * cos_argp + cos_raan * sin_argp * cos_inc
        R[1, 1] = -sin_raan * sin_argp + cos_raan * cos_argp * cos_inc
        R[1, 2] = -cos_raan * sin_inc
        R[2, 0] = sin_argp * sin_inc
        R[2, 1] = cos_argp * sin_inc
        R[2, 2] = cos_inc

        # Convert to inertial frame
        r_ijk = np.dot(R, r_pqw) * u.km
        v_ijk = np.dot(R, v_pqw) * u.km / u.s

        return r_ijk, v_ijk

    def propagate(self, time_of_flight):
        """Propagate orbit for a given time"""
        nu_rad = self.nu.to(u.rad).value
        ecc_val = self.ecc.value if hasattr(self.ecc, "value") else self.ecc

        # Mean anomaly at epoch
        E0 = 2 * np.arctan(np.sqrt((1 - ecc_val) / (1 + ecc_val)) * np.tan(nu_rad / 2))
        M0 = E0 - ecc_val * np.sin(E0)

        # Mean motion
        k = self.attractor.k.to(u.km**3 / u.s**2)
        a = self.a.to(u.km)
        n = np.sqrt(k / a**3)

        tof_seconds = time_of_flight.to(u.s).value
        M = M0 + n.value * tof_seconds

        def kepler_equation(E):
            return E - ecc_val * np.sin(E) - M

        E = root(kepler_equation, M).x[0]

        # True anomaly
        nu = 2 * np.arctan(np.sqrt((1 + ecc_val) / (1 - ecc_val)) * np.tan(E / 2))

        new_epoch = self.epoch + time_of_flight

        return Orbit(
            self.attractor,
            self.a,
            self.ecc,
            self.inc,
            self.raan,
            self.argp,
            nu * u.rad,
            epoch=new_epoch,
        )

    def apply_maneuver(self, maneuver, intermediate=False):
        """Apply a maneuver to the orbit"""
        if intermediate:
            orbits = []

        r, v = self.r, self.v
        orbit = self

        for dt, dv in maneuver.impulses:
            # Propagate to impulse time
            if dt > 0:
                orbit = orbit.propagate(dt)
                r, v = orbit.r, orbit.v

            # Apply impulse
            v_new = v + dv

            r_val = r.to(u.km).value
            v_new_val = v_new.to(u.km / u.s).value
            k = orbit.attractor.k.to(u.km**3 / u.s**2).value

            r_norm = np.linalg.norm(r_val)
            v_norm = np.linalg.norm(v_new_val)
            if r_norm < 1e-10:
                print("Warning: Position vector near zero")
                return None

            h = np.cross(r_val, v_new_val)
            h_norm = np.linalg.norm(h)
            if h_norm < 1e-10:
                print("Warning: Angular momentum near zero")
                return None

            e_vec = np.cross(v_new_val, h) / k - r_val / r_norm
            ecc = np.linalg.norm(e_vec)
            energy = (v_norm * v_norm / 2) - k / r_norm

            if abs(energy) < 1e-10:
                a = 1e6
            else:
                a = -k / (2 * energy)

            if a < 0 or a > 1e10:
                a = r_norm

            inc = np.arccos(h[2] / h_norm)
            n = np.cross([0, 0, 1], h)
            n_norm = np.linalg.norm(n)

            if n_norm > 1e-10:
                raan = np.arccos(n[0] / n_norm)
                if n[1] < 0:
                    raan = 2 * np.pi - raan
            else:
                raan = 0.0

            if ecc > 1e-10 and n_norm > 1e-10:
                argp = np.arccos(np.clip(np.dot(n, e_vec) / (n_norm * ecc), -1, 1))
                if e_vec[2] < 0:
                    argp = 2 * np.pi - argp
            else:
                argp = 0.0

            if ecc > 1e-10:
                nu = np.arccos(np.clip(np.dot(e_vec, r_val) / (ecc * r_norm), -1, 1))
                if np.dot(r_val, v_new_val) < 0:
                    nu = 2 * np.pi - nu
            else:
                if n_norm > 1e-10:
                    nu = np.arccos(np.clip(np.dot(n, r_val) / (n_norm * r_norm), -1, 1))
                    if r_val[2] < 0:
                        nu = 2 * np.pi - nu
                else:
                    nu = np.arctan2(r_val[1], r_val[0])
                    if nu < 0:
                        nu += 2 * np.pi

            new_orbit = Orbit(
                attractor=orbit.attractor,
                a=abs(a) * u.km,
                ecc=ecc * u.one,
                inc=inc * u.rad,
                raan=raan * u.rad,
                argp=argp * u.rad,
                nu=nu * u.rad,
                epoch=orbit.epoch + dt if hasattr(orbit, "epoch") else Time.now(),
            )

            if intermediate:
                orbits.append(new_orbit)

            orbit = new_orbit

        if intermediate:
            return orbits
        else:
            return orbit

    def _compute_elements_from_rv(self):
        """Compute orbital elements from position and velocity vectors"""
        r = self.r.to(u.km)
        v = self.v.to(u.km / u.s)
        r_mag = np.linalg.norm(r.value)
        v_mag = np.linalg.norm(v.value)

        h_vec = np.cross(r.value, v.value)
        h = np.linalg.norm(h_vec)

        z_unit = np.array([0, 0, 1])
        n_vec = np.cross(z_unit, h_vec)
        n = np.linalg.norm(n_vec)

        mu = self.attractor.k.to(u.km**3 / u.s**2).value
        e_vec = np.cross(v.value, h_vec) / mu - r.value / r_mag

        self.ecc = np.linalg.norm(e_vec)
        self.a = h**2 / (mu * (1 - self.ecc**2))
        self.inc = np.arccos(h_vec[2] / h)
        self.raan = (
            np.arccos(n_vec[0] / n)
            if n_vec[1] >= 0
            else 2 * np.pi - np.arccos(n_vec[0] / n)
        )

        if self.ecc > 1e-10:
            self.argp = np.arccos(np.dot(n_vec, e_vec) / (n * self.ecc))
            if e_vec[2] < 0:
                self.argp = 2 * np.pi - self.argp
            self.nu = np.arccos(np.dot(e_vec, r.value) / (self.ecc * r_mag))
            if np.dot(r.value, v.value) < 0:
                self.nu = 2 * np.pi - self.nu
        else:
            self.argp = 0.0
            cp = np.cross(n_vec, r.value)
            if cp[2] >= 0:
                self.nu = np.arccos(np.dot(n_vec, r.value) / (n * r_mag))
            else:
                self.nu = 2 * np.pi - np.arccos(np.dot(n_vec, r.value) / (n * r_mag))

        self.a = self.a * u.km
        self.ecc = self.ecc * u.dimensionless_unscaled
        self.inc = self.inc * u.rad
        self.raan = self.raan * u.rad
        self.argp = self.argp * u.rad
        self.nu = self.nu * u.rad

    def propagate_to_anomaly(self, nu):
        """
        Propagate orbit to a specific true anomaly.

        Parameters
        ----------
        nu : ~astropy.units.Quantity
            True anomaly to propagate to

        Returns
        -------
        Orbit
            New orbit at the specified true anomaly
        """
        return Orbit(
            attractor=self.attractor,
            a=self.a,
            ecc=self.ecc,
            inc=self.inc,
            raan=self.raan,
            argp=self.argp,
            nu=nu,
            epoch=self.epoch,
        )


class Maneuver:
    """
    Replacement for poliastro's Maneuver class.

    This class represents a series of impulsive velocity changes.
    """

    def __init__(self, impulses=None):
        """Initialize a maneuver with a list of impulses"""
        self.impulses = impulses if impulses is not None else []

    @classmethod
    def impulse(cls, dv):
        """Create a maneuver from a single impulse"""
        return cls([(0 * u.s, dv)])

    @classmethod
    def hohmann(cls, orbit, r_f):
        """Create a Hohmann transfer maneuver."""
        k = orbit.attractor.k.to(u.km**3 / u.s**2)

        # Get the current position and velocity
        r_current = orbit.r.to(u.km).value
        v_current = orbit.v.to(u.km / u.s).value

        # For circular orbits, use semi-major axis as radius
        if orbit.ecc < 1e-5:
            r_i = orbit.a.to(u.km).value
        else:
            # For elliptical orbits, use the current radius
            r_i = np.linalg.norm(r_current)

        if hasattr(r_f, "to"):
            r_f = r_f.to(u.km).value

        # Calculate semi-major axis of the transfer orbit
        a_transfer = (r_i + r_f) / 2

        # Calculate velocities
        v_i = np.sqrt(k.value / r_i)  # Current circular velocity
        v_f = np.sqrt(k.value / r_f)  # Target circular velocity

        # Calculate transfer orbit velocities at periapsis and apoapsis
        v_trans_peri = np.sqrt(k.value * (2 / r_i - 1 / a_transfer))
        v_trans_apo = np.sqrt(k.value * (2 / r_f - 1 / a_transfer))

        # Calculate delta-v magnitudes
        if r_f > r_i:
            # Outbound transfer (from inner to outer orbit)
            dv1_mag = v_trans_peri - v_i
            dv2_mag = v_f - v_trans_apo
        else:
            # Inbound transfer (from outer to inner orbit)
            dv1_mag = v_i - v_trans_apo
            dv2_mag = v_trans_peri - v_f

        # Calculate the direction of the velocity change
        # This is critical for ensuring tangency
        v_norm = np.linalg.norm(v_current)
        if v_norm < 1e-10:
            # Handle edge case of very low velocity
            r_norm = np.linalg.norm(r_current)
            if r_norm < 1e-10:
                v_unit = np.array([1, 0, 0])
            else:
                # For a body at rest, the velocity should be perpendicular to position
                # This ensures the transfer is tangent to the orbit
                z_unit = np.array([0, 0, 1])
                v_unit = np.cross(z_unit, r_current / r_norm)
                v_unit = v_unit / np.linalg.norm(v_unit)
        else:
            # Use the current velocity direction for the impulse
            # This ensures the transfer is tangent to the orbit
            v_unit = v_current / v_norm

        # Create the impulses with proper units
        dv1 = (dv1_mag * v_unit) * (u.km / u.s)
        dv2 = (dv2_mag * v_unit) * (u.km / u.s)

        # Calculate transfer time (half-period of the transfer orbit)
        t_transfer = np.pi * np.sqrt(a_transfer**3 / k.value) * u.s

        # Create and return the maneuver
        maneuver = cls()
        maneuver.impulses = [(0 * u.s, dv1), (t_transfer, dv2)]
        return maneuver

    @classmethod
    def bielliptic(cls, orbit, r_b, r_f):
        """Create a bi-elliptic transfer maneuver"""
        k = orbit.attractor.k.to(u.km**3 / u.s**2)

        # Get the current position and velocity
        r_current = orbit.r.to(u.km).value
        v_current = orbit.v.to(u.km / u.s).value

        # For circular orbits, use semi-major axis as radius
        if orbit.ecc < 1e-5:
            r_i = orbit.a.to(u.km).value
        else:
            # For elliptical orbits, use the current radius
            r_i = np.linalg.norm(r_current)

        # Convert r_i to quantity with units
        r_i = r_i * u.km

        if hasattr(r_b, "unit"):
            r_b = r_b.to(u.km)
        else:
            r_b = r_b * u.km

        if hasattr(r_f, "unit"):
            r_f = r_f.to(u.km)
        else:
            r_f = r_f * u.km

        # Calculate semi-major axes of the two transfer ellipses
        a_trans1 = (r_i + r_b) / 2
        a_trans2 = (r_b + r_f) / 2

        # Calculate velocities at key points
        v_i = np.sqrt(k / r_i).to(u.km / u.s)  # Velocity at initial orbit
        v_f = np.sqrt(k / r_f).to(u.km / u.s)  # Velocity at final orbit
        v_b = np.sqrt(k / r_b).to(u.km / u.s)  # Velocity at intermediate point

        # Calculate velocities on transfer ellipses
        v_peri1 = np.sqrt(k * (2 / r_i - 1 / a_trans1)).to(
            u.km / u.s
        )  # At periapsis of first transfer
        v_apo1 = np.sqrt(k * (2 / r_b - 1 / a_trans1)).to(
            u.km / u.s
        )  # At apoapsis of first transfer
        v_peri2 = np.sqrt(k * (2 / r_b - 1 / a_trans2)).to(
            u.km / u.s
        )  # At periapsis of second transfer
        v_apo2 = np.sqrt(k * (2 / r_f - 1 / a_trans2)).to(
            u.km / u.s
        )  # At apoapsis of second transfer

        # Calculate delta-v magnitudes for each impulse
        dv_1 = (v_peri1 - v_i).to(u.km / u.s).value  # First impulse
        dv_2 = (
            (v_peri2 - v_apo1).to(u.km / u.s).value
        )  # Second impulse at intermediate point
        dv_3 = (v_f - v_apo2).to(u.km / u.s).value  # Third impulse at final orbit

        # Calculate the direction of the velocity change
        # This is critical for ensuring tangency
        v_norm = np.linalg.norm(v_current)
        if v_norm < 1e-10:
            r_norm = np.linalg.norm(r_current)
            if r_norm < 1e-10:
                unit_v = np.array([1, 0, 0])
            else:
                # For a body at rest, the velocity should be perpendicular to position
                # This ensures the transfer is tangent to the orbit
                z_unit = np.array([0, 0, 1])
                unit_v = np.cross(z_unit, r_current / r_norm)
                unit_v = unit_v / np.linalg.norm(unit_v)
        else:
            # Use the current velocity direction for the impulse
            # This ensures the transfer is tangent to the orbit
            unit_v = v_current / v_norm

        # Create the impulses with proper units
        dv1 = (dv_1 * unit_v) * u.km / u.s
        dv2 = (dv_2 * unit_v) * u.km / u.s
        dv3 = (dv_3 * unit_v) * u.km / u.s

        # Calculate transfer times (half-periods of the transfer ellipses)
        t_trans1 = (np.pi * np.sqrt(a_trans1**3 / k)).to(u.s)
        t_trans2 = (np.pi * np.sqrt(a_trans2**3 / k)).to(u.s)

        # Create and return the maneuver
        maneuver = cls()
        maneuver.impulses = [
            (0 * u.s, dv1),
            (t_trans1, dv2),
            (t_trans1 + t_trans2, dv3),
        ]
        return maneuver

    def get_total_cost(self):
        """Get the total delta-v cost of the maneuver"""
        total_dv = 0 * u.km / u.s
        for _, dv in self.impulses:
            dv_components = [component.to(u.km / u.s) for component in dv]
            dv_norm = (
                np.sqrt(sum(component.value**2 for component in dv_components))
                * u.km
                / u.s
            )
            total_dv += dv_norm
        return total_dv

    def get_total_time(self):
        """Get the total duration of the maneuver"""
        if not self.impulses:
            return 0 * u.s
        return self.impulses[-1][0]


def coe2rv(k, p, ecc, inc, raan, argp, nu):
    """
    Convert classical orbital elements to position and velocity vectors.

    Parameters
    ----------
    k : float
        Gravitational parameter (km^3/s^2)
    p : float
        Semi-latus rectum (km)
    ecc : float
        Eccentricity
    inc : float
        Inclination (rad)
    raan : float
        Right ascension of ascending node (rad)
    argp : float
        Argument of perigee (rad)
    nu : float
        True anomaly (rad)

    Returns
    -------
    r : ndarray
        Position vector (km)
    v : ndarray
        Velocity vector (km/s)
    """
    r_pqw = np.array(
        [
            p * np.cos(nu) / (1 + ecc * np.cos(nu)),
            p * np.sin(nu) / (1 + ecc * np.cos(nu)),
            0,
        ]
    )
    v_pqw = np.array(
        [-np.sqrt(k / p) * np.sin(nu), np.sqrt(k / p) * (ecc + np.cos(nu)), 0]
    )

    cos_raan, sin_raan = np.cos(raan), np.sin(raan)
    cos_inc, sin_inc = np.cos(inc), np.sin(inc)
    cos_argp, sin_argp = np.cos(argp), np.sin(argp)

    R = np.zeros((3, 3))
    R[0, 0] = cos_raan * cos_argp - sin_raan * sin_argp * cos_inc
    R[0, 1] = -cos_raan * sin_argp - sin_raan * cos_argp * cos_inc
    R[0, 2] = sin_raan * sin_inc
    R[1, 0] = sin_raan * cos_argp + cos_raan * sin_argp * cos_inc
    R[1, 1] = -sin_raan * sin_argp + cos_raan * cos_argp * cos_inc
    R[1, 2] = -cos_raan * sin_inc
    R[2, 0] = sin_argp * sin_inc
    R[2, 1] = cos_argp * sin_inc
    R[2, 2] = cos_inc

    r_ijk = np.dot(R, r_pqw)
    v_ijk = np.dot(R, v_pqw)

    return r_ijk, v_ijk


def lambert_problem(k, r0, r, tof, M=0, numiter=35, rtol=1e-8):
    """
    Solves Lambert's problem using a simplified approach.

    Parameters
    ----------
    k : float
        Gravitational parameter of the attracting body
    r0 : array
        Initial position vector
    r : array
        Final position vector
    tof : float
        Time of flight
    M : int
        Number of revolutions (0 for direct transfer)
    numiter : int
        Maximum number of iterations
    rtol : float
        Relative tolerance for convergence

    Returns
    -------
    v0, v : array
        Initial and final velocity vectors
    """
    r0_norm = np.linalg.norm(r0)
    r_norm = np.linalg.norm(r)

    cos_dnu = np.dot(r0, r) / (r0_norm * r_norm)
    sin_dnu = np.linalg.norm(np.cross(r0, r)) / (r0_norm * r_norm)
    dnu = np.arctan2(sin_dnu, cos_dnu)

    c = np.sqrt(r0_norm**2 + r_norm**2 - 2 * r0_norm * r_norm * cos_dnu)
    s = (r0_norm + r_norm + c) / 2
    a_min = s / 2

    t_min = np.pi * np.sqrt(a_min**3 / k) * (1 + M)
    if tof < t_min:
        raise ValueError(f"Time of flight is too short: {tof} < {t_min}")

    a = a_min * 1.01

    for i in range(numiter):
        alpha = 2 * np.arcsin(np.sqrt(s / (2 * a)))
        beta = 2 * np.arcsin(np.sqrt((s - c) / (2 * a)))
        if dnu > np.pi:
            beta = -beta

        t_elliptic = np.sqrt(a**3 / k) * (
            alpha - beta - (np.sin(alpha) - np.sin(beta)) + 2 * np.pi * M
        )

        if abs(t_elliptic - tof) < rtol * tof:
            break

        a = a * (tof / t_elliptic) ** (2 / 3)

    f = 1 - r_norm / a * (1 - np.cos(dnu))
    g = r0_norm * r_norm * np.sin(dnu) / np.sqrt(k * a)
    fdot = (
        np.sqrt(k / a)
        * np.tan(dnu / 2)
        * ((1 - np.cos(dnu)) / a - 1 / r0_norm - 1 / r_norm)
    )
    gdot = 1 - r0_norm / a * (1 - np.cos(dnu))

    v0 = (r - f * r0) / g
    v_final = fdot * r0 + gdot * v0

    return v0, v_final


def iod_lambert(k, r1, r2, tof, M=0, **kwargs):
    """Solve Lambert's problem using scipy.optimize.

    Parameters
    ----------
    k : float
        Standard gravitational parameter of the attractor
    r1 : array
        Initial position vector
    r2 : array
        Final position vector
    tof : float
        Time of flight
    M : int, optional
        Number of revolutions, default to 0 (direct transfer)

    Returns
    -------
    v1, v2 : tuple
        Velocity vectors at r1 and r2 that satisfy Lambert's problem
    """
    r1 = np.asarray(r1).flatten()
    r2 = np.asarray(r2).flatten()

    r1_norm = np.linalg.norm(r1)
    r2_norm = np.linalg.norm(r2)

    cos_dtheta = np.dot(r1, r2) / (r1_norm * r2_norm)
    long_way = kwargs.get("long_way", False)

    cos_dtheta = min(1.0, max(-1.0, cos_dtheta))
    if long_way:
        dtheta = 2 * np.pi - np.arccos(cos_dtheta)
    else:
        dtheta = np.arccos(cos_dtheta)

    chord = np.sqrt(r1_norm**2 + r2_norm**2 - 2 * r1_norm * r2_norm * cos_dtheta)
    s = (r1_norm + r2_norm + chord) / 2.0
    area = np.sqrt(s * (s - r1_norm) * (s - r2_norm) * (s - chord))

    def tof_equation(x):
        y = np.sqrt(1 - x**2)
        z = x * y
        a = s / (2 * (1 - x))

        if M == 0:
            t_elliptic = np.sqrt(a**3 / k) * (np.arccos(x) - z)
        else:
            t_elliptic = np.sqrt(a**3 / k) * (2 * np.pi * M + np.arccos(x) - z)

        return t_elliptic - tof

    x0 = 0.5
    result = minimize(lambda x: abs(tof_equation(x[0])), [x0], bounds=[(-0.999, 0.999)])
    x = result.x[0]

    a = s / (2 * (1 - x))
    p = 4 * a * (1 - x) * (1 - x) / s

    f = 1 - r2_norm / p * (1 - np.cos(dtheta))
    g = r1_norm * r2_norm * np.sin(dtheta) / np.sqrt(k * p)

    v1 = (r2 - f * r1) / g
    v2 = (1 / g) * ((1 - r1_norm / p * (1 - np.cos(dtheta))) * r2 - r1)

    return v1, v2


def plot_orbits(orbits, title="Orbit Visualization", limit=None):
    """Plot multiple orbits in 3D space using matplotlib"""
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection="3d")

    colors = ["blue", "red", "green", "purple", "orange", "cyan"]

    for i, (name, orbit) in enumerate(orbits.items()):
        color = colors[i % len(colors)]

        nu_vals = np.linspace(0, 2 * np.pi, 100)
        r_orbit = []

        for nu in nu_vals:
            p = orbit.a * (1 - orbit.ecc**2)
            r_val = p / (1 + orbit.ecc * np.cos(nu))

            x_pqw = r_val * np.cos(nu)
            y_pqw = r_val * np.sin(nu)
            z_pqw = 0

            cos_raan, sin_raan = np.cos(orbit.raan), np.sin(orbit.raan)
            cos_inc, sin_inc = np.cos(orbit.inc), np.sin(orbit.inc)
            cos_argp, sin_argp = np.cos(orbit.argp), np.sin(orbit.argp)

            R = np.zeros((3, 3))
            R[0, 0] = cos_raan * cos_argp - sin_raan * sin_argp * cos_inc
            R[0, 1] = -cos_raan * sin_argp - sin_raan * cos_argp * cos_inc
            R[0, 2] = sin_raan * sin_inc
            R[1, 0] = sin_raan * cos_argp + cos_raan * sin_argp * cos_inc
            R[1, 1] = -sin_raan * sin_argp + cos_raan * cos_argp * cos_inc
            R[1, 2] = -cos_raan * sin_inc
            R[2, 0] = sin_argp * sin_inc
            R[2, 1] = cos_argp * sin_inc
            R[2, 2] = cos_inc

            pos_pqw = np.array([x_pqw, y_pqw, z_pqw])
            pos_ijk = np.dot(R, pos_pqw)
            r_orbit.append(pos_ijk)

        r_orbit = np.array(r_orbit)

        ax.plot(r_orbit[:, 0], r_orbit[:, 1], r_orbit[:, 2], label=name, color=color)
        ax.scatter(orbit.r[0], orbit.r[1], orbit.r[2], color=color, marker="o")

    u_, v_ = np.mgrid[0 : 2 * np.pi : 20j, 0 : np.pi : 10j]
    x_ = orbit.attractor.radius.to(u.km).value * np.cos(u_) * np.sin(v_)
    y_ = orbit.attractor.radius.to(u.km).value * np.sin(u_) * np.sin(v_)
    z_ = orbit.attractor.radius.to(u.km).value * np.cos(v_)
    ax.plot_surface(x_, y_, z_, color="gray", alpha=0.2)

    if limit:
        ax.set_xlim(-limit, limit)
        ax.set_ylim(-limit, limit)
        ax.set_zlim(-limit, limit)

    ax.set_xlabel("X (km)")
    ax.set_ylabel("Y (km)")
    ax.set_zlabel("Z (km)")
    ax.set_title(title)
    ax.legend()

    plt.tight_layout()
    return fig


def plot_orbit_3d(orbit, label=None, color="#3366CC", n_points=100, **kwargs):
    """Plot a 3D trajectory."""
    figsize = kwargs.pop("figsize", (10, 8))
    fig = plt.figure(figsize=figsize, **kwargs)
    ax = fig.add_subplot(111, projection="3d")

    nu_points = np.linspace(0, 2 * np.pi, n_points)
    r_points = []

    for nu in nu_points:
        original_nu = orbit.nu
        orbit.nu = nu * u.rad
        r_pos, _ = orbit._compute_rv()
        r_points.append(r_pos)
        orbit.nu = original_nu

    r_points = np.array([p.value for p in r_points])
    x = r_points[:, 0]
    y = r_points[:, 1]
    z = r_points[:, 2]

    orbit_label = label if label else f"Orbit (a={orbit.a:.1f}, e={orbit.ecc:.3f})"
    ax.plot(x, y, z, color=color, label=orbit_label)

    theta, phi = np.mgrid[0 : 2 * np.pi : 20j, 0 : np.pi : 10j]
    radius = orbit.attractor.radius.to(u.km).value
    x_b = radius * np.cos(theta) * np.sin(phi)
    y_b = radius * np.sin(theta) * np.sin(phi)
    z_b = radius * np.cos(phi)
    ax.plot_surface(x_b, y_b, z_b, color="gray", alpha=0.3)

    max_range = np.max([x.max() - x.min(), y.max() - y.min(), z.max() - z.min()])
    mid_x = (x.max() + x.min()) * 0.5
    mid_y = (y.max() + y.min()) * 0.5
    mid_z = (z.max() + z.min()) * 0.5
    ax.set_xlim(mid_x - max_range / 2, mid_x + max_range / 2)
    ax.set_ylim(mid_y - max_range / 2, mid_y + max_range / 2)
    ax.set_zlim(mid_z - max_range / 2, mid_z + max_range / 2)

    ax.set_xlabel("X (km)")
    ax.set_ylabel("Y (km)")
    ax.set_zlabel("Z (km)")
    ax.set_title("3D Orbit Plot")
    ax.legend()

    plt.tight_layout()
    return fig


def _compute_elements_from_rv(r, v, k):
    """Compute orbital elements from position and velocity vectors."""
    r = np.asarray(r)
    v = np.asarray(v)

    h = np.cross(r, v)
    n = np.cross([0, 0, 1], h)

    r_norm = np.linalg.norm(r)
    v_norm = np.linalg.norm(v)
    e = ((v_norm**2 - k / r_norm) * r - np.dot(r, v) * v) / k

    ecc = np.linalg.norm(e)
    h_norm = np.linalg.norm(h)
    p = h_norm**2 / k

    inc = np.arccos(h[2] / h_norm)
    n_norm = np.linalg.norm(n)

    if n_norm != 0:
        raan = np.arccos(n[0] / n_norm)
        if n[1] < 0:
            raan = 2 * np.pi - raan
    else:
        raan = 0

    if ecc > 1e-10:
        argp = np.arccos(np.dot(n, e) / (n_norm * ecc))
        if e[2] < 0:
            argp = 2 * np.pi - argp
    else:
        argp = 0

    if ecc > 1e-10:
        nu = np.arccos(np.dot(e, r) / (ecc * r_norm))
        if np.dot(r, v) < 0:
            nu = 2 * np.pi - nu
    else:
        cp = np.cross(n, r)
        if cp[2] >= 0:
            nu = np.arccos(np.dot(n, r) / (n_norm * r_norm))
        else:
            nu = 2 * np.pi - np.arccos(np.dot(n, r) / (n_norm * r_norm))

    return p, ecc, inc, raan, argp, nu

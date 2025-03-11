"""This module contains custom maneuvers for the Astrodynamics Visual Calculator."""

import numpy as np
from astropy import units as u

from astrokit import Maneuver, iod_lambert

# pylint: disable=invalid-name  # Allow standard astronomical notation like 'M'


def lambert(orbit_i, orbit_f, M=0, **kwargs):
    """Compute Lambert maneuver between two orbits.

    Parameters
    ----------
    orbit_i : Orbit
        Initial orbit
    orbit_f : Orbit
        Final orbit
    M : int, optional
        Number of revolutions, default to 0 (direct transfer)
    **kwargs : dict
        Additional keyword arguments to pass to the Lambert solver

    Returns
    -------
    Maneuver
        Lambert maneuver
    """
    # Get initial and final position vectors
    r0 = orbit_i.r
    rf = orbit_f.r

    # Time of flight computation
    tof = (orbit_f.epoch - orbit_i.epoch).to(u.s).value

    # Compute velocities using the Lambert solver
    k = orbit_i.attractor.k.value  # Gravitational parameter
    v0, vf = iod_lambert(k, r0.value, rf.value, tof, M=M, **kwargs)

    # Convert to astropy units
    v0 = v0 * u.m / u.s
    vf = vf * u.m / u.s

    # Create the maneuver (impulses at departure and arrival)
    dv0 = v0 - orbit_i.v
    dvf = vf - orbit_f.v

    return Maneuver([(0.0 * u.s, dv0), (tof * u.s, dvf)])


def spiral_transfer(initial_orbit, final_orbit, step_size=None, num_steps=10):
    """Calculate a spiral transfer between two orbits.

    A spiral transfer is a series of small maneuvers that gradually change the orbit.
    This is useful for low-thrust propulsion systems.

    Parameters
    ----------
    initial_orbit : Orbit
        Initial orbit
    final_orbit : Orbit
        Final orbit
    step_size : float, optional
        Size of each step in km, by default None
    num_steps : int, optional
        Number of steps, by default 10

    Returns
    -------
    Maneuver
        Combined maneuver
    """
    if initial_orbit.a > final_orbit.a:
        # Decreasing semi-major axis - step size calculation remains the same
        # but we note the direction for potential future use
        _ = -1  # Direction is stored here for future implementation
    else:
        # Increasing semi-major axis
        _ = 1  # Direction is stored here for future implementation

    # Calculate step size if not provided
    if step_size is None:
        step_size = abs(final_orbit.a - initial_orbit.a) / num_steps

    # Calculate number of steps if step size is provided
    else:
        num_steps = int(abs(final_orbit.a - initial_orbit.a) / step_size)
        num_steps = max(num_steps, 2)  # At least 2 steps

    # Create a series of maneuvers
    total_impulse = np.zeros(3) * u.m / u.s

    current_orbit = initial_orbit
    for i in range(num_steps):
        # Calculate the target orbit for this step
        step_fraction = (i + 1) / num_steps
        target_a = initial_orbit.a + step_fraction * (final_orbit.a - initial_orbit.a)

        # Create a new orbit with intermediate semi-major axis
        target_orbit = current_orbit.change_a(target_a)

        # Create a Hohmann transfer to the target orbit
        maneuver = Maneuver.hohmann(current_orbit, target_orbit)

        # Add the impulse to the total
        total_impulse += maneuver.get_total_impulse()

        # Update the current orbit
        current_orbit = target_orbit

    # Create a new maneuver with the total impulse
    combined_maneuver = Maneuver([(0.0 * u.s, total_impulse)])

    return combined_maneuver


def plane_change(orbit, inc_target, argp_target=None, raan_target=None):
    """Calculate a plane change maneuver.

    Parameters
    ----------
    orbit : Orbit
        Initial orbit
    inc_target : float
        Target inclination in radians
    argp_target : float, optional
        Target argument of periapsis in radians, by default None
    raan_target : float, optional
        Target right ascension of ascending node in radians, by default None

    Returns
    -------
    Maneuver
        Plane change maneuver
    """
    # Extract initial orbital elements
    inc_initial = orbit.inc
    argp_initial = orbit.argp if argp_target is not None else None
    raan_initial = orbit.raan if raan_target is not None else None

    # Create vectors for initial and target orientations
    # Note: h_initial vector is calculated but reserved for future implementation
    # of more complex plane changes where angular momentum vector is needed
    _ = orbit.h_vec  # Store for future use

    # Calculate the required velocity change
    if argp_target is None and raan_target is None:
        # Simple inclination change only
        delta_inc = abs(inc_target - inc_initial)
        v = np.sqrt(orbit.attractor.k / orbit.a)
        dv = 2 * v * np.sin(delta_inc / 2)

        # Direction of the velocity change
        if abs(inc_initial) < 1e-5 and abs(inc_target) < 1e-5:
            # Both orbits are equatorial, no plane change needed
            return Maneuver([(0.0 * u.s, [0, 0, 0] * u.m / u.s)])

        # Calculate the velocity change vector
        # For simple inclination change, apply at the nodes
        dv_vector = [0, 0, dv] * u.m / u.s
    else:
        # More complex change involving argp and/or raan
        # This is a simplified approach - a more complete solution would
        # require considering the 3D geometry more carefully

        # For now, we'll just use a simple approximation
        delta_inc = abs(inc_target - inc_initial)
        delta_raan = abs(raan_target - raan_initial) if raan_target is not None else 0
        delta_argp = abs(argp_target - argp_initial) if argp_target is not None else 0

        # Calculate approximate dv based on combined angular change
        total_angular_change = np.sqrt(
            delta_inc**2 + delta_raan**2 * np.sin(inc_initial) ** 2 + delta_argp**2
        )
        v = np.sqrt(orbit.attractor.k / orbit.a)
        dv = 2 * v * np.sin(total_angular_change / 2)

        # Use a simple approximation for the direction
        dv_vector = [0, 0, dv] * u.m / u.s

    # Create the maneuver
    maneuver = Maneuver([(0.0 * u.s, dv_vector)])

    return maneuver

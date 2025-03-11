"""
Model module for the Astrodynamics Visual Calculator.
Contains the calculations and data for the application.
"""

# pylint: disable=broad-exception-caught  # Necessary for UI robustness in Streamlit app

import datetime
import warnings
import os
from PIL import Image
import numpy as np
import plotly.graph_objects as go
import streamlit as st
from astropy.time import Time
from astropy import units as u
from custom_maneuvers import lambert  # Used in define_maneuver_types
from astrokit import Orbit, Maneuver, BODIES
from util import handle_calculation_error


class OrbitModel:
    """
    Model for orbit calculations.
    """

    def __init__(self):
        """Initialize the orbit model."""
        # Celestial bodies dictionary from our module
        self.bodies = BODIES

        # Default to Earth
        self.attractor = self.bodies["Earth"]

    def set_attractor(self, attractor_name):
        """Set the attractor (central body)."""
        try:
            self.attractor = self.bodies[attractor_name]
        except KeyError:
            # Default to Earth if not found
            self.attractor = self.bodies["Earth"]
            warnings.warn(
                f"Attractor {attractor_name} not found. Using Earth.", stacklevel=2
            )

    @handle_calculation_error
    def create_orbit(self, a, ecc, inc, raan, argp, nu, epoch=None):
        """Create an orbit from orbital elements."""
        # Ensure all values have proper units
        a = a * u.km if not hasattr(a, "unit") else a.to(u.km)
        ecc = ecc * u.one if not hasattr(ecc, "unit") else ecc
        inc = inc * u.deg if not hasattr(inc, "unit") else inc.to(u.deg)
        raan = raan * u.deg if not hasattr(raan, "unit") else raan.to(u.deg)
        argp = argp * u.deg if not hasattr(argp, "unit") else argp.to(u.deg)
        nu = nu * u.deg if not hasattr(nu, "unit") else nu.to(u.deg)

        # Create orbit using our custom Orbit class
        return Orbit.from_classical(
            self.attractor,
            a=a,
            ecc=ecc,
            inc=inc,
            raan=raan,
            argp=argp,
            nu=nu,
            epoch=epoch,
        )

    @handle_calculation_error
    def calculate_hohmann_transfer(self, orbit1, orbit2):
        """Calculate a Hohmann transfer between two orbits."""
        # Get the radius of the initial orbit (in km)
        r_i = orbit1.a.to(
            u.km
        ).value  # Use semi-major axis for (assumed) circular orbits
        # Get the radius of the target orbit (in km)
        r_f = orbit2.a.to(u.km).value

        # Add units
        r_i = r_i * u.km
        r_f = r_f * u.km

        # Check for orbit intersection
        earth_radius = self.attractor.radius.to(u.km)
        if r_i < earth_radius or r_f < earth_radius:
            st.error("Transfer orbit intersects with Earth!")
            return None, None

        # Create the Hohmann transfer maneuver
        maneuver = Maneuver.hohmann(orbit1, r_f)
        dv = maneuver.get_total_cost()

        return maneuver, dv

    @handle_calculation_error
    def calculate_bielliptic_transfer(self, orbit1, orbit2, r_b):
        """Calculate a bi-elliptic transfer between two orbits."""
        # Get the radius of the target orbit
        r_f = (
            orbit2.a.value * (1 - orbit2.ecc**2) / (1 + orbit2.ecc * np.cos(0))
        )  # radius at nu=0

        maneuver = Maneuver.bielliptic(orbit1, r_b=r_b, r_f=r_f)
        dv = maneuver.get_total_cost()
        return maneuver, dv

    @handle_calculation_error
    def calculate_orbit_period(self, orbit):
        """Calculate the orbit period."""
        return orbit.period

    @handle_calculation_error
    def calculate_orbit_energy(self, orbit):
        """Calculate the specific orbital energy."""
        return orbit.energy

    @handle_calculation_error
    def calculate_velocity(self, orbit, position=None):
        """Calculate the velocity at a specific position."""
        if position is None:
            # Return current orbital velocity
            return orbit.v
        else:
            # Compute velocity at a particular distance from central body
            r_norm = np.linalg.norm(position)
            mu = orbit.attractor.k
            a = orbit.a
            v_norm = np.sqrt(mu * (2 / r_norm - 1 / a))
            return v_norm * u.m / u.s


def configure_page():
    """Configures the page layout and title."""
    st.set_page_config(
        page_title="Orbit maneuver calculator",
        page_icon="🚀",
        layout="wide",
        initial_sidebar_state="expanded",
    )


def define_main_attractors():
    """Define the main attractors for the orbits."""
    return BODIES


def planet_texture(planet):
    """Returns the texture path of a planet."""
    planet_textures = {
        "Mercury": "textures/mercury.jpg",
        "Venus": "textures/venus.jpg",
        "Earth": "textures/earth.jpg",
        "Moon": "textures/moon.jpg",
        "Mars": "textures/mars.jpg",
        "Jupiter": "textures/jupiter.jpg",
        "Saturn": "textures/saturn.jpg",
        "Uranus": "textures/uranus.jpg",
        "Neptune": "textures/neptune.jpg",
        "Pluto": "textures/ceres.jpg",
        "Sun": "textures/sun.jpg",
    }
    return planet_textures.get(planet, None)


def to_unit(value, unit):
    """Converts a value to the specified time unit."""
    if unit == "seconds":
        return value * u.s
    elif unit == "minutes":
        return value * u.min
    elif unit == "hours":
        return value * u.h
    return value * u.day


def get_body_lighting(body_name):
    """Get lighting parameters for each celestial body."""
    lighting_params = {
        "Sun": dict(ambient=1.0, diffuse=0.0, fresnel=0.0, specular=0.0, roughness=1.0),
        "Mercury": dict(
            ambient=0.5, diffuse=1.0, fresnel=0.1, specular=0.7, roughness=0.7
        ),
        "Venus": dict(
            ambient=0.6, diffuse=0.9, fresnel=0.2, specular=0.3, roughness=0.8
        ),
        "Earth": dict(
            ambient=0.6, diffuse=1.0, fresnel=0.2, specular=0.4, roughness=0.9
        ),
        "Moon": dict(
            ambient=0.4, diffuse=1.0, fresnel=0.1, specular=0.5, roughness=0.95
        ),
        "Mars": dict(
            ambient=0.5, diffuse=1.0, fresnel=0.1, specular=0.4, roughness=0.9
        ),
        "Jupiter": dict(
            ambient=0.4, diffuse=0.9, fresnel=0.3, specular=0.6, roughness=0.5
        ),
        "Saturn": dict(
            ambient=0.4, diffuse=0.9, fresnel=0.3, specular=0.6, roughness=0.5
        ),
        "Uranus": dict(
            ambient=0.3, diffuse=0.9, fresnel=0.3, specular=0.6, roughness=0.5
        ),
        "Neptune": dict(
            ambient=0.3, diffuse=0.9, fresnel=0.3, specular=0.6, roughness=0.5
        ),
    }
    return lighting_params.get(body_name, lighting_params["Earth"])


@handle_calculation_error
def plotly_orbit_plotter(orbits, attractor, title=None, figsize=(1200, 800)):
    """Plot orbits using Plotly."""
    fig = go.Figure()

    # Colors for different orbits and points
    colors = {
        "Initial Orbit": "#1f77b4",  # blue
        "Transfer Orbit": "#ff7f0e",  # orange
        "Target Orbit": "#2ca02c",  # green
        "Lambert Transfer": "#d62728",  # red
        "Initial Position": "#9467bd",  # purple
        "Target Position": "#8c564b",  # brown
        "Transfer Point": "#e377c2",  # pink
        "Periapsis": "#17becf",  # cyan
        "Apoapsis": "#bcbd22",  # yellow-green
        "Node 1": "#7f7f7f",  # gray
        "Node 2": "#ffbb78",  # light orange
    }

    radius = attractor.radius.to(u.km).value
    theta = np.linspace(0, 2 * np.pi, 100)
    phi = np.linspace(0, np.pi, 50)
    theta_grid, phi_grid = np.meshgrid(theta, phi)
    x = radius * np.cos(theta_grid) * np.sin(phi_grid)
    y = radius * np.sin(theta_grid) * np.sin(phi_grid)
    z = radius * np.cos(phi_grid)

    texture_path = f"textures/{attractor.name.lower()}.jpg"
    if os.path.exists(texture_path):
        texture = np.array(Image.open(texture_path))

        # Create texture coordinates
        tex_u = (np.pi + theta_grid) / (2 * np.pi)
        tex_v = phi_grid / np.pi
        height, width, _ = texture.shape
        u_idx = (tex_u * width).astype(int) % width
        v_idx = (tex_v * height).astype(int) % height
        surface_color = texture[v_idx, u_idx]

        n_colors = 100
        sampled_colors = texture[:: height // n_colors, width // 2]
        colorscale = [
            [i / n_colors, f"rgb({r},{g},{b})"]
            for i, (r, g, b) in enumerate(sampled_colors[:n_colors])
        ]

        lighting = get_body_lighting(attractor.name)
        fig.add_trace(
            go.Surface(
                x=x,
                y=y,
                z=z,
                surfacecolor=np.mean(surface_color, axis=2),
                colorscale=colorscale,
                showscale=False,
                lighting=lighting,
                opacity=1.0,
            )
        )
    else:
        fig.add_trace(
            go.Surface(
                x=x,
                y=y,
                z=z,
                colorscale=[[0, "#8B4513"], [1, "#CD853F"]],
                opacity=0.8,
                showscale=False,
                name=attractor.name,
            )
        )

    max_distance = 0
    orbit_positions = {}

    def add_orbit_trace(name, orbit, nu_range=None):
        nonlocal max_distance

        # Generate points along the orbit
        if nu_range is None:
            if name == "Transfer Orbit":
                # Plot the complete transfer orbit (full 360 degrees)
                nu_vals = np.linspace(0, 2 * np.pi, 100) * u.rad
            else:
                nu_vals = np.linspace(0, 2 * np.pi, 100) * u.rad
        else:
            nu_vals = nu_range

        positions = []
        for nu in nu_vals:
            orbit_at_nu = orbit.propagate_to_anomaly(nu)
            positions.append(orbit_at_nu.r.to(u.km).value)

        positions = np.array(positions)
        orbit_positions[name] = positions
        orbit_max = np.max(np.linalg.norm(positions, axis=1))
        max_distance = max(max_distance, orbit_max)

        fig.add_trace(
            go.Scatter3d(
                x=positions[:, 0],
                y=positions[:, 1],
                z=positions[:, 2],
                mode="lines",
                line=dict(color=colors.get(name, "#9467bd"), width=4),
                name=name,
            )
        )
        return positions

    def add_marker(position, name, color, size=6, symbol="circle"):
        fig.add_trace(
            go.Scatter3d(
                x=[position[0]],
                y=[position[1]],
                z=[position[2]],
                mode="markers",
                marker=dict(color=color, size=size, symbol=symbol),
                name=name,
            )
        )

    # Calculate orbital nodes and best transfer points
    def find_best_transfer_window(initial_orbit, target_orbit):
        """Find the best transfer window between two orbits."""
        # Calculate the orbital planes' normal vectors
        h1 = np.cross(
            initial_orbit.r.to(u.km).value, initial_orbit.v.to(u.km / u.s).value
        )
        h2 = np.cross(
            target_orbit.r.to(u.km).value, target_orbit.v.to(u.km / u.s).value
        )

        if np.linalg.norm(h1) < 1e-10 or np.linalg.norm(h2) < 1e-10:
            # Handle edge case of zero angular momentum
            return None, None

        h1 = h1 / np.linalg.norm(h1)
        h2 = h2 / np.linalg.norm(h2)

        # Calculate the line of nodes (intersection of the two orbital planes)
        node_vector = np.cross(h1, h2)
        node_norm = np.linalg.norm(node_vector)

        if node_norm < 1e-10:
            # Orbits are in the same plane
            return None, None

        node_vector = node_vector / node_norm

        # Find the points where this line intersects the orbits
        # We'll sample points along each orbit and find the closest to the node line
        best_points = []

        for orbit, _ in [(initial_orbit, "Initial"), (target_orbit, "Target")]:
            nu_vals = np.linspace(0, 2 * np.pi, 360) * u.rad
            min_dist = float("inf")
            best_point = None
            best_nu = None

            for nu in nu_vals:
                orbit_at_nu = orbit.propagate_to_anomaly(nu)
                r = orbit_at_nu.r.to(u.km).value

                # Calculate distance from point to node line
                # d = |r × n| where n is the unit vector along the node line
                dist = np.linalg.norm(np.cross(r, node_vector))

                if dist < min_dist:
                    min_dist = dist
                    best_point = r
                    best_nu = nu

            if best_point is not None:
                best_points.append((best_point, best_nu))

        if len(best_points) < 2:
            return None, None

        return best_points[0], best_points[1]

    for name, orbit in orbits.items():
        if orbit is None:
            continue
        add_orbit_trace(name, orbit)

        if name in ["Initial Orbit", "Target Orbit"]:
            periapsis_pos = orbit.propagate_to_anomaly(0 * u.deg).r.to(u.km).value
            apoapsis_pos = orbit.propagate_to_anomaly(180 * u.deg).r.to(u.km).value
            add_marker(
                periapsis_pos, f"{name} Periapsis", colors.get("Periapsis", "#17becf")
            )
            add_marker(
                apoapsis_pos, f"{name} Apoapsis", colors.get("Apoapsis", "#bcbd22")
            )

        # Add current position with distinct color and larger size
        current_pos = orbit.r.to(u.km).value
        position_name = f"{name} Position"
        position_color = colors.get(
            (
                "Initial Position"
                if "Initial" in name
                else "Target Position" if "Target" in name else name
            ),
            "#9467bd",
        )
        add_marker(current_pos, position_name, position_color, size=8, symbol="diamond")

    if "Initial Orbit" in orbits and "Target Orbit" in orbits:
        initial_orbit = orbits["Initial Orbit"]
        target_orbit = orbits["Target Orbit"]

        # Find the best transfer window
        initial_node, target_node = find_best_transfer_window(
            initial_orbit, target_orbit
        )

        if initial_node is not None and target_node is not None:
            initial_point, initial_nu = initial_node
            target_point, target_nu = target_node

            # Add markers for the nodes
            add_marker(
                initial_point,
                "Initial Orbit Node",
                colors.get("Node 1", "#7f7f7f"),
                size=10,
                symbol="cross",
            )
            add_marker(
                target_point,
                "Target Orbit Node",
                colors.get("Node 2", "#ffbb78"),
                size=10,
                symbol="cross",
            )

            # Add a line connecting the nodes
            fig.add_trace(
                go.Scatter3d(
                    x=[initial_point[0], target_point[0]],
                    y=[initial_point[1], target_point[1]],
                    z=[initial_point[2], target_point[2]],
                    mode="lines",
                    line=dict(color="#7f7f7f", width=2, dash="dash"),
                    name="Node Line",
                )
            )

            # If we have a transfer orbit, add markers for the transfer points
            if "Transfer Orbit" in orbits:
                transfer_orbit = orbits["Transfer Orbit"]

                # Get the current position of the initial orbit - this is where the transfer begins
                initial_pos = initial_orbit.r.to(u.km).value

                # Calculate the transfer orbit's final position (at 180 degrees from start)
                transfer_final = (
                    transfer_orbit.propagate_to_anomaly(
                        (transfer_orbit.nu + 180 * u.deg) % (360 * u.deg)
                    )
                    .r.to(u.km)
                    .value
                )

                # Add markers for the transfer points with distinct color
                add_marker(
                    initial_pos,
                    "Transfer Start",
                    colors.get("Transfer Point", "#e377c2"),
                    size=10,
                    symbol="diamond",
                )
                add_marker(
                    transfer_final,
                    "Transfer End",
                    colors.get("Transfer Point", "#e377c2"),
                    size=10,
                    symbol="diamond",
                )

                # Add a line connecting the transfer points
                fig.add_trace(
                    go.Scatter3d(
                        x=[initial_pos[0], transfer_final[0]],
                        y=[initial_pos[1], transfer_final[1]],
                        z=[initial_pos[2], transfer_final[2]],
                        mode="lines",
                        line=dict(
                            color=colors.get("Transfer Point", "#e377c2"),
                            width=2,
                            dash="dash",
                        ),
                        name="Transfer Path",
                    )
                )

    fig.update_layout(
        title=title,
        width=figsize[0],
        height=figsize[1],
        scene=dict(
            xaxis=dict(range=[-max_distance * 1.1, max_distance * 1.1], title="X [km]"),
            yaxis=dict(range=[-max_distance * 1.1, max_distance * 1.1], title="Y [km]"),
            zaxis=dict(range=[-max_distance * 1.1, max_distance * 1.1], title="Z [km]"),
            aspectmode="cube",
            camera=dict(eye=dict(x=1.5, y=1.5, z=1.5)),
        ),
        legend=dict(x=0, y=1),
        template="plotly_dark",
        margin=dict(l=0, r=0, t=30, b=0),
    )
    return fig


@handle_calculation_error
def plot_groundplots(orbit, attractor, hours=1, figsize=(700, 500)):
    """Plot ground track in a simplified manner."""
    fig = go.Figure()
    time_points = np.linspace(0, hours * 3600, 100) * u.s
    latitudes = []
    longitudes = []

    for time in time_points:
        orbit_at_time = orbit.propagate(time)
        r_inertial = orbit_at_time.r.to(u.km).value

        # Very simplified Earth-rotation approach
        earth_rotation_rate = 7.2921159e-5  # rad/s
        rotation_angle = earth_rotation_rate * time.to(u.s).value
        cos_angle = np.cos(rotation_angle)
        sin_angle = np.sin(rotation_angle)
        rotation_matrix = np.array(
            [[cos_angle, sin_angle, 0], [-sin_angle, cos_angle, 0], [0, 0, 1]]
        )
        r_body_fixed = rotation_matrix @ r_inertial

        r_norm = np.linalg.norm(r_body_fixed)
        lat = np.arcsin(r_body_fixed[2] / r_norm)
        lon = np.arctan2(r_body_fixed[1], r_body_fixed[0])

        latitudes.append(lat * 180 / np.pi)
        longitudes.append(lon * 180 / np.pi)

    fig.add_trace(
        go.Scattergeo(
            lon=longitudes,
            lat=latitudes,
            mode="lines",
            line=dict(width=2, color="red"),
            name="Ground Track",
        )
    )
    fig.add_trace(
        go.Scattergeo(
            lon=[longitudes[0]],
            lat=[latitudes[0]],
            mode="markers",
            marker=dict(size=8, color="blue"),
            name="Starting Position",
        )
    )

    fig.update_layout(
        title=f"Ground Track for Orbit around {attractor.name} ({hours} hours)",
        width=figsize[0],
        height=figsize[1],
        geo=dict(
            projection_type="orthographic",
            showland=True,
            showcountries=True,
            showocean=True,
            countrycolor="gray",
            landcolor="lightgray",
            oceancolor="lightblue",
            showcoastlines=True,
            coastlinecolor="gray",
        ),
        template="plotly_dark",
    )
    return fig


def get_orbit_parameters(epoch, attractor, orbit_type="initial", **kwargs):
    """
    Get orbit parameters from user input or default values.

    Returns a tuple:
        (attractor, a, ecc, inc, raan, argp, nu, epoch)
    """
    col1, col2 = st.columns(2)

    # Get default values from kwargs or set defaults
    altitude = kwargs.get("altitude", 500.0)
    eccentricity = kwargs.get("eccentricity", 0.0)
    inclination = kwargs.get("inclination", 0.0)
    raan = kwargs.get("raan", 0.0)
    argp = kwargs.get("argp", 0.0)
    nu = kwargs.get("nu", 0.0)

    with col1:
        altitude = st.number_input(
            f"{orbit_type.capitalize()} orbit altitude (km)",
            min_value=0.0,
            value=float(altitude),
            format="%.2f",
            key=f"{orbit_type}_altitude",
        )
        eccentricity = st.number_input(
            f"{orbit_type.capitalize()} orbit eccentricity",
            min_value=0.0,
            max_value=0.999,
            value=float(eccentricity),
            format="%.2f",
            key=f"{orbit_type}_eccentricity",
        )
        inclination = st.number_input(
            f"{orbit_type.capitalize()} orbit inclination (deg)",
            min_value=0.0,
            max_value=180.0,
            value=float(inclination),
            format="%.2f",
            key=f"{orbit_type}_inclination",
        )

    with col2:
        raan = st.number_input(
            f"{orbit_type.capitalize()} orbit RAAN (deg)",
            min_value=0.0,
            max_value=360.0,
            value=float(raan),
            format="%.2f",
            key=f"{orbit_type}_raan",
        )
        argp = st.number_input(
            f"{orbit_type.capitalize()} orbit argument of periapsis (deg)",
            min_value=0.0,
            max_value=360.0,
            value=float(argp),
            format="%.2f",
            key=f"{orbit_type}_argp",
        )
        nu = st.number_input(
            f"{orbit_type.capitalize()} orbit true anomaly (deg)",
            min_value=0.0,
            max_value=360.0,
            value=float(nu),
            format="%.2f",
            key=f"{orbit_type}_nu",
        )

    # Convert altitude to kilometers
    if hasattr(altitude, "value"):
        altitude = float(altitude.value)

    radius_km = attractor.radius.to(u.km)
    a = (altitude * u.km) + radius_km

    return (
        attractor,
        a,
        float(eccentricity) * u.one,
        float(inclination) * u.deg,
        float(raan) * u.deg,
        float(argp) * u.deg,
        float(nu) * u.deg,
        epoch,
    )


def get_mission_epoch():
    """Returns the mission epoch from Streamlit sidebar inputs."""
    now = datetime.datetime.now()
    date = st.sidebar.date_input("Select the mission epoch", value=now)
    time = st.sidebar.time_input("Select the mission epoch time", value=now.time())
    date = datetime.datetime(
        date.year, date.month, date.day, time.hour, time.minute, time.second
    )
    return Time(date, scale="utc")


def define_maneuver_types():
    """
    Define the available types of orbital maneuvers.
    """
    return {
        "Hohmann transfer": Maneuver.hohmann,
        "Bielliptic transfer": Maneuver.bielliptic,
        "Lambert transfer": lambert,
    }


def show_maneuver_data(maneuver, dv=None):
    """Display maneuver data including equations and delta-v information."""
    if dv is not None:
        st.sidebar.metric("Total ΔV", f"{dv.to(u.km / u.s).value:.2f} km/s")
        if hasattr(maneuver, "impulses") and len(maneuver.impulses) > 1:
            for i, (dt, dv_i) in enumerate(maneuver.impulses, 1):
                st.sidebar.metric(
                    f"ΔV {i}",
                    f"{np.linalg.norm(dv_i.to(u.km / u.s).value):.2f} km/s",
                    f"at t = {dt.to(u.hour).value:.2f} hours",
                )

    # Show equations based on number of impulses
    if isinstance(maneuver, Maneuver):
        n_impulses = len(maneuver.impulses)
        if n_impulses == 2:
            with st.sidebar.expander("Hohmann transfer equation"):
                st.latex(
                    r"\Delta v = \sqrt{\frac{2\mu}{r_1} - \frac{\mu}{a}} - \sqrt{\frac{\mu}{r_1}}"
                )
                st.markdown(
                    r"""
                    The Hohmann transfer equation is used to calculate the delta-v required
                    to transfer from one circular orbit to another.
                    """
                )
        elif n_impulses == 3:
            with st.sidebar.expander("Bielliptic transfer equation"):
                st.latex(
                    r"\Delta v = \sqrt{\frac{2\mu}{r_1} - \frac{\mu}{a}} "
                    r"- \sqrt{\frac{\mu}{r_1}} "
                    r"+ \sqrt{\frac{2\mu}{r_1} - \frac{\mu}{r_b}} "
                    r"- \sqrt{\frac{\mu}{r_b}}"
                )
                st.markdown(
                    r"""
                    A bielliptic transfer uses two intermediate impulses (three total) to
                    transfer between orbits with potentially lower overall Δv than a Hohmann,
                    depending on the ratio between the orbits.
                    """
                )
        else:
            with st.sidebar.expander("Lambert transfer equation"):
                st.latex(
                    r"\Delta v_1 = ||\vec{v}_1 - \vec{v}_{i}|| \quad "
                    r"\Delta v_2 = ||\vec{v}_2 - \vec{v}_{f}|| \quad "
                    r"\Delta v_{\text{total}} = \Delta v_1 + \Delta v_2"
                )
                st.markdown(
                    r"""
                    A Lambert transfer can connect any two points on two orbits in a specified
                    time of flight, yielding initial and final Δv to change orbits accordingly.
                    """
                )


def create_orbit_from_params(orbit_model, params):
    """
    Create an orbit from parameters returned by get_orbit_parameters.
    """
    return orbit_model.create_orbit(
        params[1].value,  # semi-major axis in km
        params[2].value,  # eccentricity
        params[3].value,  # inclination in degrees
        params[4].value,  # raan
        params[5].value,  # argp
        params[6].value,  # nu
        params[7],  # epoch
    )

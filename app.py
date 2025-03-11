"""
Orbit Maneuver Calculator - A Streamlit application for visualizing and calculating
orbital maneuvers in astrodynamics.

This module serves as the main entry point for the Streamlit application and handles
the user interface, input collection, and calculation of orbital maneuvers including
Hohmann transfers, Lambert transfers, and Bielliptic transfers.

The app now uses our custom astrokit module for astrodynamics calculations and Plotly
for interactive visualization of orbits and maneuvers.
"""

import numpy as np
import streamlit as st
from astropy import units as u
import pandas as pd
from astrokit import iod_lambert

# Use our custom astrokit module for celestial bodies and orbit calculations
from astrokit import Orbit, Maneuver, BODIES
from util import time_range, handle_calculation_error
from model import (
    configure_page,
    define_main_attractors,
    define_maneuver_types,
    get_mission_epoch,
    get_orbit_parameters,
    show_maneuver_data,
    plotly_orbit_plotter,
    plot_groundplots,
    planet_texture,
    OrbitModel,
    create_orbit_from_params,
)
from orbit_transfer_plot import OrbitTransferPlot
from lambert_plot import LambertPlot
from get_position_velocity import GetPositionVectors
from text_content import ORBIT_EXPLANATIONS

configure_page()
planets = define_main_attractors()
maneuver_types = define_maneuver_types()  # Renamed to avoid conflict
mission_epoch_global = get_mission_epoch()  # Renamed to avoid conflict

st.title("Orbit maneuver calculator")
st.write(ORBIT_EXPLANATIONS["intro"])
st.sidebar.markdown(
    ORBIT_EXPLANATIONS["mission_epoch"].format(mission_epoch=mission_epoch_global)
)
st.info(ORBIT_EXPLANATIONS["info"])

with st.expander("⚠️ Recomended reading before you use this app"):
    st.markdown(ORBIT_EXPLANATIONS["recommended_reading"])
    # First lets explain the difference between the two types of maneuvers: Hohmann and Bielliptic
    st.header("A comparisson between Hohmann and Bielliptic transfers")
    st.write(ORBIT_EXPLANATIONS["hohmann_bielliptic"])

    # Create OrbitTransferPlot with the required parameters
    orbit_transfer_plot = OrbitTransferPlot(
        r_p1=7000,  # Initial orbit periapsis (km)
        r_a1=7000,  # Initial orbit apoapsis (km)
        r_p2=42000,  # Target orbit periapsis (km)
        r_a2=42000,  # Target orbit apoapsis (km)
        body_name="Earth",  # Central body
    )

    # Use the plot_orbits method instead of plot and plot_zoomed
    fig = orbit_transfer_plot.plot_orbits()

    st.plotly_chart(fig, use_container_width=True)

    st.markdown(ORBIT_EXPLANATIONS["hohmann_bielliptic_comparison"])

    st.header("Lambert's Problem Visualized")
    st.markdown(ORBIT_EXPLANATIONS["lambert_problem"])

    # Updated lines for LambertPlot
    lambert_plot = LambertPlot()
    lambert_figure = lambert_plot.create_plot()
    st.plotly_chart(lambert_figure, use_container_width=True)


# Main application logic
@handle_calculation_error
def calculate_and_display_maneuver(
    selected_maneuver_type, orbit_initial, model, epoch, central_body
):
    """
    Calculate and display the selected maneuver type.

    Parameters
    ----------
    selected_maneuver_type : str
        The type of maneuver to calculate
    orbit_initial : Orbit
        The initial orbit
    model : OrbitModel
        The orbit model to use for calculations
    epoch : Time
        The mission epoch
    central_body : CelestialBody
        The central body

    Returns
    -------
    dict
        Dictionary of orbits to display
    tuple
        Maneuver and delta-v if available, otherwise (None, None)
    """
    orbits_dict = {"Initial Orbit": orbit_initial}
    maneuver_obj = None
    delta_v = None

    # Get target orbit parameters based on maneuver type
    target_params = {
        "Hohmann transfer": {"altitude": 541.0},
        "Bielliptic transfer": {"altitude": 1500.0},
        "Lambert transfer": {
            "altitude": 1221.0,
            "eccentricity": 0.1,
            "inclination": 55.0,
            "raan": 0.0,
            "argp": 29.0,
            "nu": 185.0,
        },
    }

    if selected_maneuver_type not in target_params:
        st.warning("Selected maneuver type not recognized. Using default parameters.")

    # Create target orbit
    target_orbit_params = get_orbit_parameters(
        epoch, central_body, "target", **target_params.get(selected_maneuver_type, {})
    )
    target_orbit = create_orbit_from_params(model, target_orbit_params)
    orbits_dict["Target Orbit"] = target_orbit

    # Calculate maneuver based on type
    if selected_maneuver_type == "Hohmann transfer":
        maneuver_obj, delta_v = model.calculate_hohmann_transfer(
            orbit_initial, target_orbit
        )

        if maneuver_obj is not None:
            st.write("Maneuver created successfully")
            impulse_count = (
                len(maneuver_obj.impulses)
                if maneuver_obj and hasattr(maneuver_obj, "impulses")
                else 0
            )
            st.write(f"Number of impulses: {impulse_count}")
        else:
            st.write("Failed to create maneuver")

    elif selected_maneuver_type == "Bielliptic transfer":
        # Get intermediate radius
        r_b = st.number_input(
            "Intermediate apoapsis radius (km)",
            min_value=float(max(orbit_initial.a.value, target_orbit.a.value)),
            value=float(max(orbit_initial.a.value, target_orbit.a.value) * 2.0),
        )

        maneuver_obj, delta_v = model.calculate_bielliptic_transfer(
            orbit_initial, target_orbit, r_b
        )

    elif selected_maneuver_type == "Lambert transfer":
        # For Lambert, we need time of flight
        tof = (
            st.number_input("Time of flight (hours)", min_value=0.1, value=12.0)
            * u.hour
        )

        try:
            r1 = orbit_initial.r
            r2 = target_orbit.r
            k = orbit_initial.attractor.k.value

            v1, v2 = iod_lambert(k, r1.value, r2.value, tof.to(u.s).value)

            transfer_orbit = Orbit.from_vectors(
                orbit_initial.attractor,
                r1,
                v1 * u.m / u.s,
                epoch=orbit_initial.epoch,
            )

            # Calculate delta-v
            delta_v1 = np.linalg.norm(v1 - orbit_initial.v.value) * u.m / u.s
            delta_v2 = np.linalg.norm(v2 - target_orbit.v.value) * u.m / u.s
            total_delta_v = delta_v1 + delta_v2

            # Add transfer orbit
            orbits_dict["Lambert Transfer"] = transfer_orbit

            # Display delta-v metrics
            st.sidebar.metric(
                "Total ΔV", f"{total_delta_v.to(u.km / u.s).value:.2f} km/s"
            )
            st.sidebar.metric("Initial ΔV", f"{delta_v1.to(u.km / u.s).value:.2f} km/s")
            st.sidebar.metric("Final ΔV", f"{delta_v2.to(u.km / u.s).value:.2f} km/s")
        except (
            ValueError,
            AttributeError,
            TypeError,
            ArithmeticError,
            IndexError,
        ) as e:
            st.error(f"Error calculating Lambert transfer: {e}")

    # Apply maneuver to get transfer orbit (for Hohmann and Bielliptic)
    if (
        selected_maneuver_type in ["Hohmann transfer", "Bielliptic transfer"]
        and maneuver_obj is not None
    ):
        try:
            transfer_orbit = orbit_initial.apply_maneuver(maneuver_obj)
            if transfer_orbit is not None:
                st.write("Transfer orbit created successfully")
                orbits_dict["Transfer Orbit"] = transfer_orbit
        except (ValueError, AttributeError, TypeError) as e:
            st.error(f"Error creating transfer orbit: {e}")
            st.write(
                f"Maneuver details: {maneuver_obj.__dict__ if hasattr(maneuver_obj, '__dict__') else 'No details available'}"
            )

    # Show maneuver data if available (for Hohmann and Bielliptic)
    if (
        maneuver_obj is not None
        and delta_v is not None
        and selected_maneuver_type != "Lambert transfer"
    ):
        show_maneuver_data(maneuver_obj, delta_v)

    return orbits_dict, (maneuver_obj, delta_v)


# Add a helper function for orbit visualization
@handle_calculation_error
def visualize_orbits(orbits_dict, central_body, selected_maneuver_type, orbit_initial):
    """
    Visualize orbits using plotly_orbit_plotter.

    Parameters
    ----------
    orbits_dict : dict
        Dictionary of orbits to visualize
    central_body : CelestialBody
        The central body
    selected_maneuver_type : str
        The type of maneuver
    orbit_initial : Orbit
        The initial orbit

    Returns
    -------
    None
    """
    # Generate a safe title that handles None values
    title = selected_maneuver_type
    if orbit_initial is not None and "Target Orbit" in orbits_dict:
        try:
            target_orbit = orbits_dict["Target Orbit"]
            title = f"{selected_maneuver_type} from {orbit_initial.a.to(u.km).value:.1f} km to {target_orbit.a.to(u.km).value:.1f} km"
        except AttributeError:
            # Use basic title if there's an issue accessing attributes
            pass

    # Plot orbits
    fig = plotly_orbit_plotter(
        orbits=orbits_dict,
        attractor=central_body,
        title=title,
    )
    st.plotly_chart(fig, use_container_width=True)

    # Display orbit details in sidebar
    with st.sidebar:
        st.subheader("Orbit Details")

        # Show orbit details
        for name, orbit in orbits_dict.items():
            # Skip if orbit is None
            if orbit is None:
                continue

            with st.expander(
                f"{name} Details", expanded=True if name == "Initial Orbit" else False
            ):
                try:
                    details = {
                        "Semi-major axis": f"{orbit.a.to(u.km).value:.2f} km",
                        "Eccentricity": f"{orbit.ecc:.4f}",
                        "Inclination": f"{orbit.inc.to(u.deg).value:.2f}°",
                        "Period": f"{orbit.period.to(u.minute).value:.2f} minutes",
                    }

                    # Display each property, skipping any that cause errors
                    for property_name, property_value in details.items():
                        try:
                            st.markdown(f"**{property_name}**: {property_value}")
                        except (AttributeError, ValueError, TypeError):
                            pass

                except (
                    ValueError,
                    AttributeError,
                    TypeError,
                    KeyError,
                    IndexError,
                ) as e:
                    st.warning(f"Unable to display some orbit properties: {e}")

                # Show velocity at current position
                st.markdown(
                    f"**Current velocity**: {(np.linalg.norm(orbit.v.value) / 1000):.2f} km/s"
                )

                # Show energy
                st.markdown(
                    f"**Specific orbital energy**: {orbit.energy.value:.2e} J/kg"
                )


with st.sidebar:
    st.subheader("Maneuver planner")

    # Simplified celestial body selection with standard dropdown
    st.markdown("### 🪐 Celestial Body Selection")

    # Get planet names
    planet_names = list(planets.keys())

    # Use standard dropdown for attractor selection
    attractor_name = st.selectbox(
        "Select the main attractor:",
        options=planet_names,
        index=planet_names.index("Earth") if "Earth" in planet_names else 0,
        key="attractor_select",
    )

    # Map selected attractor to the appropriate body
    attractor = planets[attractor_name]

    # Create orbit model and set attractor
    orbit_model = OrbitModel()
    orbit_model.set_attractor(attractor_name)

    # Show a divider for better organization
    st.markdown("---")

    maneuver_type = st.selectbox(
        "Select the maneuver type", list(maneuver_types.keys())
    )
    with st.expander("Initial orbit details"):
        initial_orbit_params = get_orbit_parameters(
            mission_epoch_global, attractor, "initial", altitude=342.0
        )
        initial_orbit = create_orbit_from_params(orbit_model, initial_orbit_params)

    # Set the final orbit
    orbits = {}
    with st.expander("Target orbit details"):
        # Calculate and display the selected maneuver
        orbits, (maneuver, dv) = calculate_and_display_maneuver(
            maneuver_type, initial_orbit, orbit_model, mission_epoch_global, attractor
        )

st.subheader("Orbit Visualization")

# Call the helper function for visualization
visualize_orbits(orbits, attractor, maneuver_type, initial_orbit)

# Show the ground track if requested
with st.sidebar:
    show_groundtrack = st.checkbox("Show Ground Track")
    if show_groundtrack:
        # Generate ground track for initial orbit
        hours = st.slider("Hours to propagate", 1, 24, 6)
        ground_track = plot_groundplots(initial_orbit, attractor, hours=hours)
        st.plotly_chart(ground_track, use_container_width=True)

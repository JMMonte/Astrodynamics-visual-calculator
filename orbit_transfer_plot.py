"""
Module for plotting orbit transfers using Plotly.
Creates interactive plots of Hohmann and Bielliptic transfer trajectories.
"""

import numpy as np
import plotly.graph_objects as go
from astropy import units as u

# Replace poliastro imports with astrokit
from astrokit import Maneuver, Orbit, BODIES


class OrbitTransferPlot:
    """A class to plot orbit transfers."""

    def __init__(self, r_p1, r_a1, r_p2, r_a2, body_name="Earth"):
        """Initialize the orbit transfer plot.

        Parameters
        ----------
        r_p1 : float
            Periapsis of first orbit in km
        r_a1 : float
            Apoapsis of first orbit in km
        r_p2 : float
            Periapsis of second orbit in km
        r_a2 : float
            Apoapsis of second orbit in km
        body_name : str, optional
            Name of the central body, by default "Earth"
        """
        # Convert to proper units
        self.r_p1 = r_p1 * 1000  # km to m
        self.r_a1 = r_a1 * 1000  # km to m
        self.r_p2 = r_p2 * 1000  # km to m
        self.r_a2 = r_a2 * 1000  # km to m

        # Get the body properties from our module
        try:
            self.body = BODIES[body_name]
        except KeyError:
            # Default to Earth if body not found
            self.body = BODIES["Earth"]

        # Calculate orbit properties
        self.a1 = (self.r_p1 + self.r_a1) / 2
        self.a2 = (self.r_p2 + self.r_a2) / 2

        # Create orbits using our astrokit module with explicit units
        self.initial_orbit = Orbit.from_classical(
            self.body,
            a=self.a1 * u.km,
            ecc=((self.r_a1 - self.r_p1) / (self.r_a1 + self.r_p1)) * u.one,
            inc=0.0 * u.deg,
            raan=0.0 * u.deg,
            argp=0.0 * u.deg,
            nu=0.0 * u.deg,
        )

        self.final_orbit = Orbit.from_classical(
            self.body,
            a=self.a2 * u.km,
            ecc=((self.r_a2 - self.r_p2) / (self.r_a2 + self.r_p2)) * u.one,
            inc=0.0 * u.deg,
            raan=0.0 * u.deg,
            argp=0.0 * u.deg,
            nu=0.0 * u.deg,
        )

        # Create the maneuver
        # Ensure values have proper units
        r_a2_km = (self.r_a2 / 1000) * u.km  # Convert back to km with units
        r_b_km = max(self.r_a1, self.r_a2) * 3 / 1000 * u.km  # Convert to km with units

        self.hohmann = Maneuver.hohmann(self.initial_orbit, r_f=r_a2_km)
        self.bielliptic = Maneuver.bielliptic(
            self.initial_orbit, r_b=r_b_km, r_f=r_a2_km
        )

        # Calculate maneuver properties
        self.hoh_dv = self.hohmann.get_total_cost().value
        self.bie_dv = self.bielliptic.get_total_cost().value

    def plot_orbits(self):
        """Plot the orbits and transfer trajectory."""
        # Create figure
        fig = go.Figure()

        # Generate points for initial orbit
        theta = np.linspace(0, 2 * np.pi, 100)
        r1 = (
            self.a1
            * (1 - self.initial_orbit.ecc**2)
            / (1 + self.initial_orbit.ecc * np.cos(theta))
        )
        x1 = r1 * np.cos(theta)
        y1 = r1 * np.sin(theta)

        # Generate points for final orbit
        r2 = (
            self.a2
            * (1 - self.final_orbit.ecc**2)
            / (1 + self.final_orbit.ecc * np.cos(theta))
        )
        x2 = r2 * np.cos(theta)
        y2 = r2 * np.sin(theta)

        # Plot initial orbit
        fig.add_trace(
            go.Scatter(
                x=x1,
                y=y1,
                mode="lines",
                line=dict(color="blue", width=2),
                name="Initial Orbit",
            )
        )

        # Plot final orbit
        fig.add_trace(
            go.Scatter(
                x=x2,
                y=y2,
                mode="lines",
                line=dict(color="green", width=2),
                name="Final Orbit",
            )
        )

        # Add the central body
        body_radius = self.body.radius
        circle_points = 100
        circle_theta = np.linspace(0, 2 * np.pi, circle_points)
        circle_x = body_radius * np.cos(circle_theta)
        circle_y = body_radius * np.sin(circle_theta)

        fig.add_trace(
            go.Scatter(
                x=circle_x,
                y=circle_y,
                mode="lines",
                fill="toself",
                fillcolor="brown",
                line=dict(color="brown"),
                name=self.body.name,
            )
        )

        # Calculate Hohmann transfer orbit parameters
        if self.a1 < self.a2:  # Outbound transfer
            # For outbound transfer, periapsis is at initial orbit, apoapsis at final orbit
            hoh_rp = self.r_p1
            hoh_ra = self.r_a2
        else:  # Inbound transfer
            # For inbound transfer, periapsis is at final orbit, apoapsis at initial orbit
            hoh_rp = self.r_p2
            hoh_ra = self.r_a1

        hoh_a = (hoh_rp + hoh_ra) / 2
        hoh_e = (hoh_ra - hoh_rp) / (hoh_ra + hoh_rp)

        # Generate complete Hohmann transfer orbit
        hoh_theta = np.linspace(0, 2 * np.pi, 100)
        hoh_r = hoh_a * (1 - hoh_e**2) / (1 + hoh_e * np.cos(hoh_theta))
        hoh_x = hoh_r * np.cos(hoh_theta)
        hoh_y = hoh_r * np.sin(hoh_theta)

        # Plot the complete Hohmann transfer ellipse
        fig.add_trace(
            go.Scatter(
                x=hoh_x,
                y=hoh_y,
                mode="lines",
                line=dict(color="red", width=2, dash="dash"),
                name="Hohmann Transfer",
            )
        )

        # Calculate bielliptic transfer parameters
        r_b = max(self.r_a1, self.r_a2) * 3  # Intermediate orbit apoapsis

        # First leg of bielliptic transfer
        if self.a1 < self.a2:  # Outbound transfer
            bie1_rp = self.r_p1
            bie1_ra = r_b
        else:  # Inbound transfer
            bie1_rp = self.r_p2
            bie1_ra = r_b

        bie1_a = (bie1_rp + bie1_ra) / 2
        bie1_e = (bie1_ra - bie1_rp) / (bie1_ra + bie1_rp)

        # Generate complete first leg of bielliptic transfer
        bie1_theta = np.linspace(0, 2 * np.pi, 100)
        bie1_r = bie1_a * (1 - bie1_e**2) / (1 + bie1_e * np.cos(bie1_theta))
        bie1_x = bie1_r * np.cos(bie1_theta)
        bie1_y = bie1_r * np.sin(bie1_theta)

        # Plot the complete first leg of bielliptic transfer
        fig.add_trace(
            go.Scatter(
                x=bie1_x,
                y=bie1_y,
                mode="lines",
                line=dict(color="purple", width=2, dash="dot"),
                name="Bielliptic Transfer (1st leg)",
            )
        )

        # Second leg of bielliptic transfer
        if self.a1 < self.a2:  # Outbound transfer
            bie2_rp = self.r_a2
            bie2_ra = r_b
        else:  # Inbound transfer
            bie2_rp = self.r_a1
            bie2_ra = r_b

        bie2_a = (bie2_rp + bie2_ra) / 2
        bie2_e = (bie2_ra - bie2_rp) / (bie2_ra + bie2_rp)

        # Generate complete second leg of bielliptic transfer
        bie2_theta = np.linspace(0, 2 * np.pi, 100)
        bie2_r = bie2_a * (1 - bie2_e**2) / (1 + bie2_e * np.cos(bie2_theta))
        bie2_x = bie2_r * np.cos(bie2_theta)
        bie2_y = bie2_r * np.sin(bie2_theta)

        # Plot the complete second leg of bielliptic transfer
        fig.add_trace(
            go.Scatter(
                x=bie2_x,
                y=bie2_y,
                mode="lines",
                line=dict(color="magenta", width=2, dash="dot"),
                name="Bielliptic Transfer (2nd leg)",
            )
        )

        # Set layout
        max_radius = max(r_b, self.r_a1, self.r_a2) * 1.1
        fig.update_layout(
            title=f"Orbit Transfer Plot - Hohmann DV: {self.hoh_dv/1000:.2f} km/s, Bielliptic DV: {self.bie_dv/1000:.2f} km/s",
            xaxis=dict(
                title="X [m]",
                range=[-max_radius, max_radius],
                gridcolor="gray",
                zerolinecolor="white",
            ),
            yaxis=dict(
                title="Y [m]",
                range=[-max_radius, max_radius],
                gridcolor="gray",
                zerolinecolor="white",
                scaleanchor="x",
                scaleratio=1,
            ),
            legend=dict(x=0, y=1, orientation="h"),
            template="plotly_dark",
        )

        return fig

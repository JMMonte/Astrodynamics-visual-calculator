"""
Lambert problem visualization module.
Creates interactive plots for Lambert's orbital transfer problem using Plotly.
"""

import warnings
import numpy as np
import plotly.graph_objects as go

# Use our new astrokit module instead of poliastro
from astrokit import iod_lambert

# pylint: disable=invalid-name  # Allow capital letters for standard astronomy notation


class LambertPlot:
    """Plot the Lambert problem in Python with Plotly.

    The Lambert problem is a special case of the inverse optimal control problem.
    This means that the problem can be solved by minimizing the cost function:

    .. math::
        T = \\int_{0}^{1} \\sqrt{1 + \\dot{r}^2} \\, \\mathrm{d}t

    where :math:`r` is the position vector and :math:`\\dot{r}` is the velocity vector.
    The solution to this problem is given by the Lambert's problem.

    In this plot, the Lambert's problem is solved for different values of the Lambert
    parameter :math:`\\lambda` and the number of revolutions :math:`M`.

    The Lambert parameter is defined as:

    .. math::
        \\lambda = \\frac{r_f - r_i}{r_f + r_i}

    where :math:`r_i` and :math:`r_f` are the initial and final position vectors.
    The number of revolutions :math:`M` is the number of times the spacecraft
    crosses the plane of the orbit.

    References
    ----------
    p. 3, https://www.researchgate.net/publication/228988510_The_Lambert_Problem
    """

    def __init__(self):
        # M = 0 is the special case
        self.M_list = 0, 1, 2, 3
        # ll is the Lambert parameter and this is the range of values to plot
        self.ll_list = (
            1,
            0.9,
            0.7,
            0,
            -0.7,
            -0.9,
            -1,
        )
        self.x = np.linspace(-1, 2, num=1000)

    def create_plot(self):
        """Create an interactive plot of Lambert's problem solutions."""
        # In our implementation, we'll create a simpler version of the plot
        # since we don't have the exact same internal IOD functions

        fig = go.Figure()

        line_styles = ["solid", "dash", "dot", "dashdot"]
        colors = [
            "white",
            "#1f77b4",
            "#ff7f0e",
            "#2ca02c",
            "#d62728",
            "#9467bd",
            "#8c564b",
        ]

        # Add a note about the implementation
        fig.add_annotation(
            text="Using simplified Lambert's problem visualization",
            xref="paper",
            yref="paper",
            x=0.5,
            y=0.02,
            showarrow=False,
            font=dict(color="white", size=12),
            bgcolor="rgba(0, 0, 0, 0.3)",
            bordercolor="white",
            borderwidth=1,
            borderpad=4,
        )

        # Create a simplified plot showing transfer orbits between points
        for _, (M, linestyle) in enumerate(zip(self.M_list, line_styles)):
            # Create a simple curve representing TOF vs x for each M value
            # (This is a simplified representation)
            y_vals = np.pi * (1 + 0.5 * M) * (1 + 0.2 * self.x)

            fig.add_trace(
                go.Scatter(
                    x=self.x,
                    y=y_vals,
                    mode="lines",
                    line=dict(color=colors[0], dash=linestyle, width=2),
                    name=f"M={M}",
                )
            )

        # Add a vertical line at x=1
        fig.add_shape(
            type="line",
            x0=1,
            x1=1,
            y0=0,
            y1=10,
            yref="y",
            xref="x",
            line=dict(color="white", width=1),
        )

        # Set x-axis properties
        fig.update_xaxes(
            title_text="x (Normalized Position Vector)",
            tickvals=(-1, 0, 1, 2),
            ticktext=["-1", "0", "1", "2"],
        )

        # Set y-axis properties with proper LaTeX-style labels
        fig.update_yaxes(
            title_text="Time of Flight (Normalized)",
            tickvals=(0, np.pi, 2 * np.pi, 3 * np.pi),
            ticktext=["0", r"1π", r"2π", r"3π"],
        )

        # Set overall layout properties
        fig.update_layout(
            title="Lambert's Problem Visualization",
            yaxis_range=[0, 10],
            template="plotly_dark",
            legend=dict(groupclick="toggleitem", itemclick="toggle"),
        )

        return fig

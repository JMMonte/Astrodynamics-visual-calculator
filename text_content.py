"""
This module contains all the explanatory text for the Streamlit app.
"""

ORBIT_EXPLANATIONS = {
    "intro": """
    This app is a work in progress. Please report any issues on the [GitHub repo](https://github.com/JMMonte/Astrodynamics-visual-calculator).
    """,
    "info": """
    👈 To get started, open the sidebar on the left and select the main attractor (the body around which the spacecraft will orbit) and the maneuver type. Then, select the initial orbit and the target orbit. The app will calculate the maneuver and display the results.
    """,
    "recommended_reading": """
    This app is intended to be used by people who have a basic understanding of orbital mechanics. If you are not familiar with the concepts of orbital mechanics, you can check out the [Orbital Mechanics for Engineering Students](http://www.nssc.ac.cn/wxzygx/weixin/201607/P020160718380095698873.pdf) book. This app is based on our custom `astrokit` module which was developed to replace poliastro. The `astrokit` module provides similar functionality using Skyfield and NumPy/SciPy for improved compatibility and performance.
    """,
    "hohmann_bielliptic": """
    There are many types of maneuvers that can be performed in space. The two most common ones are the Hohmann transfer and the Bielliptic transfer. The Hohmann transfer is a maneuver that can be used to transfer from one orbit to another orbit with the same inclination. The Bielliptic transfer is a maneuver that can be used to transfer from one orbit to another orbit with different inclinations. Here's a comparisson between the two types of maneuvers:
    """,
    "hohmann_bielliptic_comparison": """
    As you can see, there are scenarios where the Hohmann transfer is more efficient than the Bielliptic transfer and vice versa. The Hohmann transfer is more efficient when the inclination of the target orbit is close to the inclination of the initial orbit. The Bielliptic transfer is more efficient when the inclination of the target orbit is far from the inclination of the initial orbit. The Bielliptic transfer is also more efficient when the target orbit is far from the initial orbit. The Hohmann transfer is more efficient when the target orbit is close to the initial orbit.
    """,
    "lambert_problem": """
    The Lambert problem is a special case of the inverse optimal control problem. This means that the problem can be solved by minimizing the cost function:

    $$T = \int_{0}^{1} \sqrt{1 + \dot{r}^2} \, \mathrm{d}t$$

    where $r$ is the position vector and $\dot{r}$ is the velocity vector.

    In this plot, the Lambert's problem is solved for different values of the Lambert parameter $\lambda$ and the number of revolutions $M$.
    The Lambert parameter is defined as:

    $$\lambda = \frac{r_f - r_i}{r_f + r_i}$$

    where $r_i$ and $r_f$ are the initial and final position vectors, respectively.
    The number of revolutions $M$ is the number of times the spacecraft crosses the plane of the orbit.
    """,
    "mission_epoch": """
    Mission epoch: {mission_epoch} UTC
    """,
}

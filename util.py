"""
Utility functions for Astrodynamics Visual Calculator.
Provides helper functions for time calculations and other common operations.
"""

import numpy as np
from astropy import units as u
from astropy.time import Time


def time_range(start, end=None, periods=50, time_format=None, scale=None):
    """
    Return an array of evenly spaced times.

    Parameters
    ----------
    start : ~astropy.time.Time, ~datetime.datetime, ~datetime.date
        Initial time.
    end : ~astropy.time.Time, ~datetime.datetime, ~datetime.date
        Final time.
    periods : int, optional
        Number of periods, default to 50.
    time_format : str, optional
        Format of the result.
    scale : str, optional
        Time scale of the result.

    Returns
    -------
    ~astropy.time.Time
        Array of time objects.
    """
    if not isinstance(start, Time):
        start = Time(start)

    if end is None:
        end = start + 1.0 * u.day

    if not isinstance(end, Time):
        end = Time(end)

    jd1 = start.jd
    jd2 = end.jd

    times = np.linspace(jd1, jd2, periods)

    result = Time(times, format="jd")

    # Apply specified format and scale if provided
    if time_format is not None:
        result.format = time_format
    if scale is not None:
        result.scale = scale

    return result


def handle_calculation_error(func):
    """
    Decorator for handling common calculation errors in a consistent way.

    Parameters
    ----------
    func : callable
        The function to wrap with error handling

    Returns
    -------
    callable
        Wrapped function with error handling
    """
    import functools
    import streamlit as st

    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        try:
            return func(*args, **kwargs)
        except (ValueError, TypeError, AttributeError) as e:
            st.error(f"Error in {func.__name__}: {e}")
            return None
        except Exception as e:
            st.error(f"Unexpected error in {func.__name__}: {e}")
            return None

    return wrapper

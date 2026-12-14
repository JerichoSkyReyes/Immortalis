"""Earth-Moon two-body geometry. Takes masses from the built bodies, not constants."""

import math

from .constants import EARTH_MOON_DISTANCE_M, G, R_EARTH_M


def barycenter_from_earth_centre_m(m_earth, m_moon, distance_m=EARTH_MOON_DISTANCE_M):
    return distance_m * m_moon / (m_earth + m_moon)


def orbital_period_days(m_earth, m_moon, distance_m=EARTH_MOON_DISTANCE_M):
    """Kepler's third law for the two-body system (ignores the Sun's pull)."""
    seconds = 2.0 * math.pi * math.sqrt(distance_m**3 / (G * (m_earth + m_moon)))
    return seconds / 86400.0


def earth_gravity_at_moon(m_earth, distance_m=EARTH_MOON_DISTANCE_M):
    return G * m_earth / distance_m**2


def force_on_moon_n(m_earth, m_moon, distance_m=EARTH_MOON_DISTANCE_M):
    return G * m_earth * m_moon / distance_m**2


def lunar_tidal_acceleration_at_earth(m_moon, distance_m=EARTH_MOON_DISTANCE_M, radius_m=R_EARTH_M):
    """Difference between the Moon's pull on the near side and on Earth's centre."""
    return 2.0 * G * m_moon * radius_m / distance_m**3

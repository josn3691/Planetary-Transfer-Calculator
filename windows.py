"""Sensible default search ranges for any pair of planets."""

import math

from config import AU, MU_SUN

def period_days(body): # Calculates how long a planet takes to orbit the Sun
    a = body["a_au"] * AU # Converts the mean distance from AU to km
    return 2 * math.pi * math.sqrt(a ** 3 / MU_SUN) / 86400 # Kepler's third law, converted from seconds to days

def synodic_days(origin, target): # Calculates the time between successive launch opportunities
    return 1 / abs(1 / period_days(origin) - 1 / period_days(target)) # How often the two planets line up again

def hohmann_days(origin, target): # Calculates the travel time of the minimum-energy (Hohmann) transfer
    a_transfer = (origin["a_au"] + target["a_au"]) * AU / 2 # Semi-major axis of the transfer ellipse
    return math.pi * math.sqrt(a_transfer ** 3 / MU_SUN) / 86400 # Half of the transfer orbit's period, in days

def default_settings(origin, target): # Picks search ranges for any pair, used when the user doesn't give them
    hoh, syn = hohmann_days(origin, target), synodic_days(origin, target) # Typical travel time and launch-window spacing
    tof_min, tof_max = int(0.5 * hoh), int(2.0 * hoh) # Searches from half to double the Hohmann travel time
    return dict(
        window_days=int(syn), # Departure window covers one full synodic period
        tof_min=tof_min, # Shortest travel time to test [days]
        tof_max=tof_max, # Longest travel time to test [days]
        dep_step=max(1, round(syn / 120)), # About 120 departure dates across the window
        tof_step=max(1, round((tof_max - tof_min) / 60)), # About 60 travel times in the range
    )

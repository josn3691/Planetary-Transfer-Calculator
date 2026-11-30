"""Sweep departure date x time-of-flight, solving Lambert's problem for every pair."""

import math
from dataclasses import dataclass
from datetime import timedelta

import numpy as np

from config import G0, ISP, MU_SUN
from lambert import solve_lambert

def burn_dv(v_inf, mu, r_orbit): # Calculates delta-v needed to leave or enter a circular parking orbit
    """Delta-v to leave (or be captured into) a circular orbit with hyperbolic excess v_inf."""
    return math.sqrt(v_inf ** 2 + 2 * mu / r_orbit) - math.sqrt(mu / r_orbit) # Difference between transfer and circular orbit speeds

def propellant_fraction(dv): # Calculates the fraction of spacecraft mass needed for fuel
    """Tsiolkovsky: fraction of initial mass that must be propellant."""
    return 1 - math.exp(-dv / (ISP * G0)) # Uses the rocket equation to calculate propellant fraction

@dataclass
class SweepResult: # Stores the calculated results for every departure date and flight time
    dep_dates: list # List of possible departure dates
    tofs: np.ndarray # Possible times of flight in days
    dv_dep: np.ndarray # Delta-v required to depart the origin planet in km/s
    dv_arr: np.ndarray # Delta-v required to enter orbit at the target planet in km/s
    dv_total: np.ndarray # Total delta-v required for the transfer
    vinf_dep: np.ndarray # Hyperbolic excess speed leaving the origin planet
    vinf_arr: np.ndarray # Hyperbolic excess speed arriving at the target planet
    prop_frac: np.ndarray # Fraction of initial mass needed as propellant

def run_sweep(eph_o, eph_t, origin, target, start, end, dep_step, tof_min, tof_max, tof_step): # Tests combinations of departure dates and travel times
    # eph_o / eph_t are the origin / target ephemerides, origin / target are their entries in BODIES
    dep_dates = [] # Stores all departure dates being tested
    d = start # Begins at the first departure date
    while d <= end: # Continues until the final departure date
        dep_dates.append(d) # Adds the current date to the list
        d += timedelta(days=dep_step) # Moves forward by the departure step

    tofs = np.arange(tof_min, tof_max + 1, tof_step) # Creates the range of flight times in days

    shape = (len(dep_dates), len(tofs)) # Sets the dimensions of the results arrays
    out = {k: np.full(shape, np.nan) for k in
           ("dv_dep", "dv_arr", "dv_total", "vinf_dep", "vinf_arr", "prop_frac")} # Initializes arrays with NaN for unsolved transfers
    r_park_o = origin["radius"] + origin["park_alt"] # Calculates the origin planet's parking orbit radius
    r_park_t = target["radius"] + target["park_alt"] # Calculates the target planet's parking orbit radius

    for i, dep in enumerate(dep_dates): # Loops through each possible departure date
        r_o, v_o = eph_o.at(dep) # Gets the origin planet's position and velocity at departure
        for j, tof in enumerate(tofs): # Tests each possible time of flight
            r_t, v_t = eph_t.at(dep + timedelta(days=int(tof))) # Gets the target planet's position and velocity at arrival
            try:
                v1, v2 = solve_lambert(r_o, r_t, tof * 86400.0, MU_SUN) # Solves for transfer velocities using Lambert's problem
            except ValueError:
                continue # Skips combinations where no Lambert solution is found
            vinf_d = np.linalg.norm(v1 - v_o) # Calculates excess velocity leaving the origin planet
            vinf_a = np.linalg.norm(v2 - v_t) # Calculates excess velocity arriving at the target planet
            dv_d = burn_dv(vinf_d, origin["mu"], r_park_o) # Calculates the departure burn
            dv_a = burn_dv(vinf_a, target["mu"], r_park_t) # Calculates the orbit capture burn
            out["vinf_dep"][i, j], out["vinf_arr"][i, j] = vinf_d, vinf_a # Stores excess velocities
            out["dv_dep"][i, j], out["dv_arr"][i, j] = dv_d, dv_a # Stores departure and arrival delta-v
            out["dv_total"][i, j] = dv_d + dv_a # Calculates total delta-v for this transfer
            out["prop_frac"][i, j] = propellant_fraction(dv_d + dv_a) # Calculates the required propellant fraction
        if (i + 1) % 10 == 0 or i == len(dep_dates) - 1: # Displays progress every 10 dates or at completion
            print(f"  swept {i + 1}/{len(dep_dates)} departure dates")

    return SweepResult(dep_dates, tofs, **out) # Returns all calculated transfer results

def find_optimum(result): # Finds the departure date and flight time with the lowest total delta-v
    """Index (i, j) of the minimum total delta-v transfer."""
    return np.unravel_index(np.nanargmin(result.dv_total), result.dv_total.shape) # Returns the row and column of the best transfer

"""Find the optimal transfer window between any two planets.

Run with no arguments to be prompted, or pass flags:

    python main.py
    python main.py --origin earth --target venus --start 2026-10-01
    python main.py --origin earth --target jupiter --start 2028-01-01 --end 2029-03-01
"""

import argparse
from datetime import date, timedelta
from pathlib import Path

from config import BODIES, MU_SUN
from horizons import fetch_ephemeris
from lambert import solve_lambert
from plots import porkchop, tof_vs_fuel, transfer_3d
from sweep import find_optimum, run_sweep
from windows import default_settings

def ask_planet(label, exclude=None): # Shows a numbered planet menu and returns the chosen planet's name
    names = [n for n in BODIES if n != exclude] # Leaves out the origin so the same planet can't be picked twice
    for k, n in enumerate(names, 1): # Prints each planet with a number
        print(f"  {k}. {n.capitalize()}")
    while True: # Keeps asking until the answer is valid
        raw = input(f"{label} planet (name or number): ").strip().lower() # Reads the typed answer
        if raw.isdigit() and 1 <= int(raw) <= len(names): # Accepts a menu number
            return names[int(raw) - 1]
        if raw in names: # Accepts a planet name
            return raw
        print("  Not a valid choice, try again.")

def ask_date(label, default): # Asks for a date, pressing Enter keeps the default
    while True:
        raw = input(f"{label} [{default}]: ").strip()
        if not raw: # Empty answer means use the default
            return default
        try:
            return date.fromisoformat(raw) # Accepts YYYY-MM-DD
        except ValueError:
            print("  Use the format YYYY-MM-DD.")

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--origin", choices=sorted(BODIES)) # Planet to depart from, prompted for if missing
    p.add_argument("--target", choices=sorted(BODIES)) # Planet to arrive at, prompted for if missing
    p.add_argument("--start", type=date.fromisoformat, help="first departure date")
    p.add_argument("--end", type=date.fromisoformat, help="last departure date (default: one synodic period)")
    p.add_argument("--tof-min", type=int, help="min travel time [days] (default: 0.5 x Hohmann)")
    p.add_argument("--tof-max", type=int, help="max travel time [days] (default: 2 x Hohmann)")
    p.add_argument("--dep-step", type=int, help="departure date step [days] (default: auto)")
    p.add_argument("--tof-step", type=int, help="travel time step [days] (default: auto)")
    p.add_argument("--out", type=Path, default=Path("output"), help="output directory")
    args = p.parse_args()

    interactive = args.origin is None or args.target is None # Only prompt when a planet wasn't given as a flag
    origin_name = args.origin or ask_planet("Origin") # Uses the flag, or asks the user
    target_name = args.target or ask_planet("Destination", exclude=origin_name) # Uses the flag, or asks the user
    if origin_name == target_name: # A transfer needs two different planets
        p.error("origin and target must be different planets")
    start = args.start or (ask_date("Earliest departure date", date.today())
                           if interactive else date.today()) # Asks for the start date only when prompting, otherwise uses today

    origin, target = BODIES[origin_name], BODIES[target_name] # Looks up each planet's data from the table
    d = default_settings(origin, target) # Default search ranges for this planet pair
    end = args.end or start + timedelta(days=d["window_days"]) # Last departure date, one synodic period after the start by default
    tof_min = args.tof_min or d["tof_min"] # Uses the flag, or the default for this pair
    tof_max = args.tof_max or d["tof_max"]
    dep_step = args.dep_step or d["dep_step"]
    tof_step = args.tof_step or d["tof_step"]
    tag = f"{origin_name}_{target_name}" # Prefix so each planet pair gets its own output files
    args.out.mkdir(exist_ok=True) # Ensure the output directory exists (e.g., 'output/')

    print(f"\n{origin['name']} -> {target['name']}: departures {start} to {end}, "
          f"travel time {tof_min}-{tof_max} d")
    print("1/4 Fetching JPL Horizons data")
    eph_o = fetch_ephemeris(origin["id"], start, end) # Fetch origin ephemeris data across the departure window
    # The target is needed from the first departure (for the plot) through the latest arrival.
    eph_t = fetch_ephemeris(target["id"], start, end + timedelta(days=tof_max)) # Fetch target ephemeris data extended by the maximum time of flight so we can track arrival positions for later departures.

    print("2/4 Sweeping departure date x travel time (Lambert solver)")
    result = run_sweep(eph_o, eph_t, origin, target, start, end,
                       dep_step, tof_min, tof_max, tof_step)

    i, j = find_optimum(result) # Locate the indices (i, j) of the trajectory with minimum total delta-v
    dep = result.dep_dates[i]
    tof = int(result.tofs[j])
    arr = dep + timedelta(days=tof)

    print("\n=== Optimal transfer (minimum total delta-v) ===") # Print out the optimal mission profile
    print(f"Departure date : {dep}")
    print(f"Arrival date   : {arr}")
    print(f"Travel time    : {tof} days")
    print(f"Departure burn : {result.dv_dep[i, j]:.2f} km/s  (v_inf {result.vinf_dep[i, j]:.2f} km/s)")
    print(f"Capture burn   : {result.dv_arr[i, j]:.2f} km/s  (v_inf {result.vinf_arr[i, j]:.2f} km/s)")
    print(f"Total delta-v  : {result.dv_total[i, j]:.2f} km/s")
    print(f"Propellant     : {100 * result.prop_frac[i, j]:.1f}% of initial mass")

    print("\n3/4 Making porkchop and travel-time/fuel plots") # Porkchop plot: contours of delta-v across departure date vs. arrival date
    porkchop(result, (i, j), args.out / f"{tag}_porkchop.png", origin, target)
    tof_vs_fuel(result, (i, j), args.out / f"{tag}_tof_vs_fuel.png", origin, target) # Trade-off curve between time of flight and fuel cost

    print("4/4 Making 3D transfer plot")
    state_o = eph_o.at(dep) # Get the origin planet's position and velocity vectors at departure
    state_t = eph_t.at(dep) # Get the target planet's position and velocity vectors at departure
    v1, _ = solve_lambert(state_o[0], eph_t.at(arr)[0], tof * 86400.0, MU_SUN) # Solve Lambert's problem explicitly for the optimal transfer burn vector (v1)
    transfer_3d(state_o, state_t, v1, dep, tof, args.out / f"{tag}_transfer_3d.png", origin, target) # Plot the 3D heliocentric trajectory from the origin to the target planet

    print(f"\nSaved plots to {args.out}/")

if __name__ == "__main__":
    main()

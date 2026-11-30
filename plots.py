"""Porkchop plot, travel-time-vs-fuel plot, and 3D transfer plot for any pair of planets."""

import math
from datetime import timedelta

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np

from config import AU, MU_SUN
from kepler import orbit_period, propagate

def _tof_levels(tofs, n=6): # Picks round-numbered travel-time contour lines that fit whatever range was searched
    step = max(10, int(round((tofs.max() - tofs.min()) / n / 10) * 10)) # Spacing between lines, rounded to a multiple of 10 days
    return np.arange(math.ceil(tofs.min() / step) * step, tofs.max(), step) # Evenly spaced levels from the shortest to longest travel time

def porkchop(result, best, path, origin, target): # result is the object holding the search grid, origin / target are the BODIES entries
    """Departure date vs arrival date, filled by total delta-v, with travel-time lines."""
    i_best, j_best = best # searches through grid and returns best i,j index
    dep = mdates.date2num(result.dep_dates)[:, None] + 0 * result.tofs[None, :] # time of flights (tofs), converts dates back into numbers and makes a 2D array using broadcasting.
    arr = dep + result.tofs[None, :] # Arrival date = departure date + travel time
    dv = np.ma.masked_invalid(result.dv_total) # invalid transfers masked as NaN, hides these invalid transfers.

    fig, ax = plt.subplots(figsize=(10, 7)) # Creates the figure and axes
    vmin = float(np.nanmin(dv)) # Cheapest transfer found, used to scale the color range
    levels = np.linspace(vmin, 1.8 * vmin, 25) # Color range scales with the best delta-v so it works for any planet pair
    cf = ax.contourf(dep, arr, dv, levels=levels, cmap="viridis_r", extend="max") # ensures colors are filled evenly for distribution
    cs = ax.contour(dep, arr, dv, levels=levels[::3], colors="k", linewidths=0.5) # Draws black delta-v contour lines
    ax.clabel(cs, fmt="%.1f", fontsize=7) # Labels the delta-v contour lines
    tof_lines = ax.contour(dep, arr, np.broadcast_to(result.tofs, dep.shape),
                           levels=_tof_levels(result.tofs), colors="white",
                           linewidths=0.6, linestyles="--") # Draws dashed white lines of constant travel time
    ax.clabel(tof_lines, fmt="%d d", fontsize=7) # Labels the travel-time lines in days
    ax.plot(dep[i_best, j_best], arr[i_best, j_best], "r*", ms=18, mec="w",
            label=f"Optimum: {result.dv_total[i_best, j_best]:.2f} km/s") # Marks the optimal transfer with a star
    ax.xaxis_date(); ax.yaxis_date() # Shows the axes as calendar dates
    fig.autofmt_xdate() # Rotates the date labels so they don't overlap
    ax.set_xlabel(f"Departure date ({origin['name']})") # Uses the chosen planet names in the labels
    ax.set_ylabel(f"Arrival date ({target['name']})")
    ax.set_title(f"{origin['name']}-{target['name']} porkchop plot: total delta-v (km/s)")
    fig.colorbar(cf, label="Total delta-v [km/s]") # Adds the color scale
    ax.legend(loc="upper left")
    fig.savefig(path, dpi=150, bbox_inches="tight") # Saves the plot to the output folder
    plt.close(fig) # Frees the figure's memory

def tof_vs_fuel(result, best, path, origin, target):
    """Every (departure, TOF) pair: travel time vs propellant fraction."""
    i_best, j_best = best # Index of the optimal transfer
    tof = np.broadcast_to(result.tofs, result.prop_frac.shape) # Travel time for every cell of the grid
    dep_num = np.broadcast_to(mdates.date2num(result.dep_dates)[:, None], tof.shape) # Departure date (as a number) for every cell
    ok = np.isfinite(result.prop_frac) # Keeps only transfers that had a Lambert solution

    fig, ax = plt.subplots(figsize=(10, 7))
    sc = ax.scatter(tof[ok], 100 * result.prop_frac[ok], c=dep_num[ok], s=6, cmap="plasma") # One dot per transfer, colored by departure date
    cb = fig.colorbar(sc, label="Departure date")
    cb.ax.yaxis.set_major_formatter(mdates.DateFormatter("%Y-%m-%d")) # Shows the color scale as calendar dates

    # Lower envelope: cheapest departure for each travel time
    env = np.nanmin(result.prop_frac, axis=0) # Lowest fuel use at each travel time across all departure dates
    ax.plot(result.tofs, 100 * env, "k-", lw=1.5, label="Best fuel at each travel time") # Draws the lower envelope
    ax.plot(result.tofs[j_best], 100 * result.prop_frac[i_best, j_best], "r*", ms=18, mec="w",
            label="Optimum") # Marks the optimal transfer with a star
    ax.set_xlabel("Travel time [days]")
    ax.set_ylabel("Propellant mass fraction [%]")
    ax.set_title(f"{origin['name']} to {target['name']}: travel time vs fuel use")
    ax.legend()
    ax.grid(alpha=0.3)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)

def _orbit_points(r, v, n=300): # Traces one full orbit from a planet's position and velocity
    T = orbit_period(r, v, MU_SUN) # Orbital period in seconds
    return np.array([propagate(r, v, t, MU_SUN)[0] for t in np.linspace(0, T, n)]) / AU # Positions along the orbit, converted to AU

def transfer_3d(state_o, state_t, v_transfer, dep, tof_days, path, origin, target):
    """3D heliocentric view: planet orbits, Sun, and the transfer arc (all in AU)."""
    r_o, v_o = state_o # Origin planet position and velocity at departure
    r_t, v_t = state_t # Target planet position and velocity at departure
    dt = tof_days * 86400 # Travel time in seconds

    arc = np.array([propagate(r_o, v_transfer, t, MU_SUN)[0]
                    for t in np.linspace(0, dt, 200)]) / AU # Points along the transfer orbit from departure to arrival
    orbit_o = _orbit_points(r_o, v_o) # Full orbit of the origin planet
    orbit_t = _orbit_points(r_t, v_t) # Full orbit of the target planet

    # Planet positions at arrival
    o_arr = propagate(r_o, v_o, dt, MU_SUN)[0] / AU # Where the origin planet ends up at arrival
    t_arr = propagate(r_t, v_t, dt, MU_SUN)[0] / AU # Where the target planet is at arrival
    arr_date = dep + timedelta(days=int(round(tof_days))) # Arrival date for the legend
    co, ct = origin["color"], target["color"] # Plot colors from the planet table

    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(projection="3d") # Creates the 3D axes
    ax.plot(*orbit_o.T, color=co, lw=1, label=f"{origin['name']} orbit")
    ax.plot(*orbit_t.T, color=ct, lw=1, label=f"{target['name']} orbit")
    ax.plot(*arc.T, color="gold", lw=3, label=f"Transfer ({tof_days:.0f} days)") # The transfer path
    ax.scatter(0, 0, 0, s=200, c="orange", label="Sun")
    ax.scatter(*(r_o / AU), s=60, c=co, marker="o", label=f"{origin['name']} at departure ({dep})")
    ax.scatter(*o_arr, s=40, c=co, marker="x", label=f"{origin['name']} at arrival")
    ax.scatter(*(r_t / AU), s=40, c=ct, marker="x", label=f"{target['name']} at departure")
    ax.scatter(*t_arr, s=60, c=ct, marker="o", label=f"{target['name']} at arrival ({arr_date})")

    lim = 1.1 * max(np.abs(orbit_o).max(), np.abs(orbit_t).max()) # Axis size scales to fit both orbits
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-0.35 * lim, 0.35 * lim) # z range is kept proportional so the view is true to scale
    ax.set_box_aspect((1, 1, 0.35))
    ax.set_xlabel("x [AU]"); ax.set_ylabel("y [AU]"); ax.set_zlabel("z [AU]")
    ax.set_title(f"Optimal {origin['name']}-{target['name']} transfer (heliocentric ecliptic frame)")
    ax.legend(loc="upper left", fontsize=8)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)

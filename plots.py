"""Beginner-friendly porkchop, travel-time-vs-fuel, and transfer-orbit plots for any pair of planets.

Same function signatures as before, plus:
  * simple=True  -> plain-language labels, annotations, minimal clutter (default)
  * simple=False -> closer to the original "expert" look (raw labels, date-coloured scatter, etc.)
  * transfer_3d is the 3D view again (with the readability upgrades); transfer_topdown is the 2D alternative
  * animate_transfer() makes a GIF of the rocket flying while both planets move
"""

import math
import warnings
from datetime import timedelta

import matplotlib.dates as mdates
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from config import AU, MU_SUN
from kepler import orbit_period, propagate

UNREALISTIC_PCT = 90  # above this propellant fraction a real rocket can't be built (rough rule of thumb)
SPACE = "#0b1020"     # background colour for the orbit plots

_STYLE = {  # bigger fonts so plots survive slides and phone screens
    "font.size": 13,
    "axes.titlesize": 18,
    "axes.titleweight": "bold",
    "axes.labelsize": 14,
    "legend.fontsize": 12,
    "hatch.color": "0.45",
}
_HALO = [pe.withStroke(linewidth=3, foreground="white")]  # white outline keeps labels readable on any colour


def _tof_levels(tofs, n=6):  # Picks round-numbered travel-time contour lines that fit whatever range was searched
    step = max(10, int(round((tofs.max() - tofs.min()) / n / 10) * 10))
    return np.arange(math.ceil(tofs.min() / step) * step, tofs.max(), step)


def _date_axis(ax, axis="x"):  # "Nov 2028" instead of "2028-10"
    a = ax.xaxis if axis == "x" else ax.yaxis
    a.set_major_locator(mdates.AutoDateLocator(minticks=4, maxticks=8))
    a.set_major_formatter(mdates.DateFormatter("%b %Y"))


# ---------------------------------------------------------------------------------------------
# Plot 1: porkchop
# ---------------------------------------------------------------------------------------------
def porkchop(result, best, path, origin, target, simple=True):
    """Departure date vs arrival date, coloured by fuel cost (total delta-v), with trip-length lines."""
    i_best, j_best = best
    dep = mdates.date2num(result.dep_dates)[:, None] + 0 * result.tofs[None, :]
    arr = dep + result.tofs[None, :]
    dv = np.ma.masked_invalid(result.dv_total)
    o, t = origin["name"], target["name"]

    vmin = float(dv.min())
    lo, hi = math.floor(vmin), math.ceil(1.8 * vmin)  # round numbers so the colour bar reads cleanly
    levels = np.linspace(lo, hi, 25)
    step = 1 if hi - lo <= 8 else 2
    ticks = np.arange(lo, hi + 1, step)

    with plt.rc_context(_STYLE):
        fig, ax = plt.subplots(figsize=(11, 8))
        # blue = cheap, red = costly (cool/hot is intuitive and reasonably colour-blind friendly)
        cf = ax.contourf(dep, arr, dv, levels=levels, cmap="coolwarm", extend="max")

        handles = []
        invalid = ~np.isfinite(result.dv_total)  # cells where the solver found no trajectory
        if invalid.any():
            ax.contourf(dep, arr, invalid.astype(float), levels=[0.5, 1.5],
                        colors=["#d9d9d9"], hatches=["//"])
            handles.append(Patch(facecolor="#d9d9d9", edgecolor="0.45", hatch="//",
                                 label="No trajectory found"))

        if not simple:  # raw fuel contours are clutter for beginners, keep them for experts
            int_levels = np.arange(math.ceil(vmin / step) * step, hi, step)
            if len(int_levels):
                cs = ax.contour(dep, arr, dv, levels=int_levels, colors="k", linewidths=0.6, alpha=0.6)
                for txt in ax.clabel(cs, fmt="%d", fontsize=9):
                    txt.set_path_effects(_HALO)

        tl = ax.contour(dep, arr, np.broadcast_to(result.tofs, dep.shape),
                        levels=_tof_levels(result.tofs), colors="0.1",
                        linewidths=0.9, linestyles="--")
        for txt in ax.clabel(tl, fmt="%d-day trip" if simple else "%d d", fontsize=10):
            txt.set_path_effects(_HALO)

        _date_axis(ax, "x"); _date_axis(ax, "y")
        plt.setp(ax.get_xticklabels(), rotation=30, ha="right")

        # star + callout (placed on whichever side has room)
        x, y = dep[i_best, j_best], arr[i_best, j_best]
        dv_best, tof_best = float(result.dv_total[i_best, j_best]), float(result.tofs[j_best])
        ax.plot(x, y, "*", color="gold", ms=26, mec="k", mew=1.5, zorder=5)
        x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
        ax.set_xlim(x0, x1); ax.set_ylim(y0, y1)
        fx, fy = (x - x0) / (x1 - x0), (y - y0) / (y1 - y0)
        # arrival is always after departure, so the upper-left corner of the plot is empty: park the callout there
        tx, ty = 0.30, 0.87
        d = mdates.num2date(x)
        label = (f"Best launch: {d:%b %d, %Y}\n{dv_best:.1f} km/s fuel cost, {tof_best:.0f}-day trip"
                 if simple else f"Optimum: {dv_best:.2f} km/s")
        ax.annotate(label, xy=(x, y), xycoords="data", xytext=(tx, ty), textcoords="axes fraction",
                    ha="center", fontsize=13, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.4", fc="white", ec="k"),
                    arrowprops=dict(arrowstyle="-|>", color="k", lw=2), zorder=6)

        cb = fig.colorbar(cf, ax=ax, pad=0.02, ticks=ticks)
        cb.set_ticklabels([str(v) for v in ticks[:-1]] + [f"{ticks[-1]}+"])
        cb.set_label("Fuel cost: how much the rocket must change speed [km/s]" if simple
                     else "Total delta-v [km/s]")
        if simple:
            cb.ax.text(0.5, 1.08, "Costly", transform=cb.ax.transAxes, ha="center", fontweight="bold")
            cb.ax.text(0.5, -0.03, "Cheap", transform=cb.ax.transAxes, ha="center", va="top",
                       fontweight="bold")

        if simple:
            ax.set_xlabel(f"Day you launch from {o}")
            ax.set_ylabel(f"Day you arrive at {t}")
            ax.set_title(f"{o}\u2013{t} launch windows: transfer cost by departure and arrival date", pad=34)
            ax.text(0.5, 1.02, "Porkchop plot of total \u0394v (lower = less propellant). Dashed lines are constant time of flight.",
                    transform=ax.transAxes, ha="center", fontsize=12, style="italic", color="0.3")
            ax.text(0.5, -0.24,
                    "How to read it: pick any spot. Left-to-right is the day you launch, bottom-to-top is the day you land.\n"
                    "The colour tells you how much fuel that trip costs. Dashed lines show how long the trip takes.",
                    transform=ax.transAxes, ha="center", va="top", fontsize=11, color="0.25")
        else:
            ax.set_xlabel(f"Departure date ({o})")
            ax.set_ylabel(f"Arrival date ({t})")
            ax.set_title(f"{o}-{t} porkchop plot: total delta-v (km/s)")
        if handles:
            ax.legend(handles=handles, loc="lower right")

        fig.savefig(path, dpi=150, bbox_inches="tight")
        plt.close(fig)


# ---------------------------------------------------------------------------------------------
# Plot 2: travel time vs fuel
# ---------------------------------------------------------------------------------------------
def tof_vs_fuel(result, best, path, origin, target, simple=True, ref_trip=None):
    """Every (departure, TOF) pair: travel time vs propellant fraction.

    ref_trip: optional (label, min_days, max_days) to shade a familiar reference range,
              e.g. ("Typical crewed plans: 6-9 months", 180, 270).
    """
    i_best, j_best = best
    tof = np.broadcast_to(result.tofs, result.prop_frac.shape)
    dep_num = np.broadcast_to(mdates.date2num(result.dep_dates)[:, None], tof.shape)
    ok = np.isfinite(result.prop_frac)
    pct = 100 * result.prop_frac
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # columns with no valid solution are all-NaN
        env = np.nanmin(pct, axis=0)  # best fuel at each travel time
    o, t = origin["name"], target["name"]
    best_tof, best_pct = float(result.tofs[j_best]), float(pct[i_best, j_best])

    with plt.rc_context(_STYLE):
        fig, ax = plt.subplots(figsize=(11, 8))
        ymin = float(np.nanmin(env)) - 4
        ax.set_ylim(ymin, 101)

        if simple:  # gray crowd of "other options" so the frontier is the hero
            ax.scatter(tof[ok], pct[ok], s=5, c="0.5", alpha=0.3, linewidths=0, zorder=1)
        else:
            sc = ax.scatter(tof[ok], pct[ok], c=dep_num[ok], s=6, cmap="plasma", zorder=1)
            cb = fig.colorbar(sc, label="Departure date")
            cb.ax.yaxis.set_major_formatter(mdates.DateFormatter("%Y-%m-%d"))

        ax.axhspan(UNREALISTIC_PCT, 101, color="red", alpha=0.10, lw=0, zorder=0)
        ax.axhline(UNREALISTIC_PCT, color="red", alpha=0.4, lw=1, ls="--")
        ax.text(0.5, (UNREALISTIC_PCT + 101) / 2,
                "Not realistic: the rocket would be almost all fuel" if simple else "Unrealistic region",
                transform=ax.get_yaxis_transform(), ha="center", va="center", color="darkred", fontsize=13)

        if ref_trip:
            lbl, lo, hi = ref_trip
            ax.axvspan(lo, hi, color="tab:green", alpha=0.12, lw=0)
            ax.text((lo + hi) / 2, ymin + 0.4, lbl, ha="center", va="bottom",
                    fontsize=11, color="darkgreen")

        ax.plot(result.tofs, env, "k-", lw=3, zorder=3,
                label="Best you can do at each trip length" if simple else "Best fuel at each travel time")
        ax.plot(best_tof, best_pct, "*", color="red", ms=24, mec="w", mew=1.5, zorder=4,
                label="Most fuel-efficient trip" if simple else "Optimum")

        if simple:
            fin = np.flatnonzero(np.isfinite(env))
            kl, kr = fin[len(fin) // 8], fin[-len(fin) // 8]
            box = dict(boxstyle="round,pad=0.3", fc="white", ec="0.5", alpha=0.9)
            ax.annotate("Short time of flight:\npropellant cost climbs steeply", xy=(result.tofs[kl], env[kl]),
                        xytext=(10, -75), textcoords="offset points", ha="left", bbox=box,
                        arrowprops=dict(arrowstyle="->", lw=1.5))
            ax.annotate("Long time of flight:\ncost rises again", xy=(result.tofs[kr], env[kr]),
                        xytext=(0, -80), textcoords="offset points", ha="center", bbox=box,
                        arrowprops=dict(arrowstyle="->", lw=1.5))
            ax.annotate(f"Sweet spot: about {best_tof:.0f} days,\n{best_pct:.0f}% of the rocket is fuel",
                        xy=(best_tof, best_pct), xytext=(130, 18), textcoords="offset points",
                        ha="left", fontweight="bold", bbox=box, arrowprops=dict(arrowstyle="->", lw=1.5))

        ax.set_xlabel("How long the trip takes [days]" if simple else "Travel time [days]")
        ax.set_ylabel("Fuel as % of rocket's launch weight\n(lower is better)" if simple
                      else "Propellant mass fraction [%]")
        ax.set_title(f"{o}\u2013{t} transfer: propellant cost vs. time of flight" if simple
                     else f"{o} to {t}: travel time vs fuel use", pad=30 if simple else 6)
        if simple:
            ax.text(0.5, 1.02, "Each point is one Lambert solution; the black line is the minimum-propellant frontier at each time of flight.",
                    transform=ax.transAxes, ha="center", fontsize=12, style="italic", color="0.3")
        ax.grid(alpha=0.3)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, frameon=False)
        fig.savefig(path, dpi=150, bbox_inches="tight")
        plt.close(fig)


# ---------------------------------------------------------------------------------------------
# Plot 3: transfer orbit (top-down) and animation
# ---------------------------------------------------------------------------------------------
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

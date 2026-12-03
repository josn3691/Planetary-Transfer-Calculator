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
def _orbit_points(r, v, n=300):  # Traces one full orbit from a planet's position and velocity
    T = orbit_period(r, v, MU_SUN)
    return np.array([propagate(r, v, t, MU_SUN)[0] for t in np.linspace(0, T, n)]) / AU


def _track(r, v, dt, n):  # Positions (AU) along a path from time 0 to dt (seconds)
    return np.array([propagate(r, v, t, MU_SUN)[0] for t in np.linspace(0, dt, n)]) / AU


def _space_axes(figsize, lim):
    fig, ax = plt.subplots(figsize=figsize, facecolor=SPACE)
    ax.set_facecolor(SPACE)
    rng = np.random.default_rng(1)  # fixed seed -> same starfield every run
    ax.scatter(rng.uniform(-lim, lim, 200), rng.uniform(-lim, lim, 200),
               s=rng.uniform(1, 7, 200), c="white", alpha=0.45, linewidths=0, zorder=0)
    ax.scatter(0, 0, s=1800, c="orange", alpha=0.15, zorder=1)  # sun glow
    ax.scatter(0, 0, s=500, c="orange", zorder=2)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.set_aspect("equal"); ax.axis("off")
    return fig, ax


def transfer_topdown(state_o, state_t, v_transfer, dep, tof_days, path, origin, target):
    """Top-down view of the solar system: both orbits, the rocket's path, and where the planets move."""
    r_o, v_o = state_o
    r_t, v_t = state_t
    dt = tof_days * 86400
    co, ct = origin["color"], target["color"]
    o, t = origin["name"], target["name"]
    arr_date = dep + timedelta(days=int(round(tof_days)))

    arc = _track(r_o, v_transfer, dt, 200)[:, :2]
    orbit_o, orbit_t = _orbit_points(r_o, v_o)[:, :2], _orbit_points(r_t, v_t)[:, :2]
    move_o, move_t = _track(r_o, v_o, dt, 120)[:, :2], _track(r_t, v_t, dt, 120)[:, :2]
    o_launch, o_arrive = move_o[0], move_o[-1]
    t_launch, t_arrive = move_t[0], move_t[-1]

    lim = 1.3 * max(np.abs(orbit_o).max(), np.abs(orbit_t).max())
    with plt.rc_context(_STYLE):
        fig, ax = _space_axes((10, 10), lim)

        ax.plot(*orbit_o.T, color=co, lw=1.2, alpha=0.8, zorder=2)
        ax.plot(*orbit_t.T, color=ct, lw=1.2, alpha=0.8, zorder=2)
        # the "aha": planets keep moving while the rocket flies
        ax.plot(*move_o.T, color=co, lw=5, alpha=0.6, ls=(0, (1, 1.5)), zorder=3)
        ax.plot(*move_t.T, color=ct, lw=5, alpha=0.6, ls=(0, (1, 1.5)), zorder=3)
        ax.plot(*arc.T, color="gold", lw=3.5, zorder=4)

        mid = len(arc) // 2  # direction arrow
        ax.annotate("", xy=arc[mid + 3], xytext=arc[mid],
                    arrowprops=dict(arrowstyle="-|>", color="gold", lw=3, mutation_scale=24), zorder=5)

        for d in range(100, int(tof_days), 100):  # day markers
            if tof_days - d < 40:
                continue
            p = propagate(r_o, v_transfer, d * 86400, MU_SUN)[0][:2] / AU
            u = p / np.hypot(*p)
            ax.scatter(*p, s=40, c="white", zorder=6)
            ax.text(*(p - 0.13 * u), f"Day {d}", color="gold", ha="center", va="center", fontsize=11)

        # planets: solid dot = the one that matters, hollow ring = where the other one is at that moment
        ax.scatter(*o_launch, s=220, c=co, ec="white", lw=1.5, zorder=7)
        ax.scatter(*t_arrive, s=220, c=ct, ec="white", lw=1.5, zorder=7)
        ax.scatter(*t_launch, s=170, facecolors="none", edgecolors=ct, lw=2, zorder=7)
        ax.scatter(*o_arrive, s=170, facecolors="none", edgecolors=co, lw=2, zorder=7)

        def tag(p, text, size=12, weight="normal", pts=62, alpha=1.0):
            u = p / np.hypot(*p)  # push the label straight away from the Sun, in screen points
            ax.annotate(text, xy=p, xytext=tuple(pts * u), textcoords="offset points", color="white",
                        ha="center", va="center", fontsize=size, fontweight=weight, alpha=alpha, zorder=8)

        ax.text(0, -0.17 * lim / 1.3, "Sun", color="orange", ha="center", va="top", fontsize=12)
        tag(o_launch, f"{o} at launch\n{dep:%b %d, %Y}", weight="bold")
        tag(t_arrive, f"{t} at arrival\n{arr_date:%b %d, %Y}", weight="bold")
        tag(t_launch, f"{t} when\nwe launch", size=11, alpha=0.75)
        tag(o_arrive, f"{o} when\nwe arrive", size=11, alpha=0.75)

        ax.set_title(f"How we get from {o} to {t}: a {tof_days:.0f}-day trip", color="white", pad=30)
        ax.text(0.5, 1.015, f"Top-down view of the solar system. We aim where {t} will be, not where it is now.",
                transform=ax.transAxes, ha="center", color="0.8", fontsize=12, style="italic")
        ax.text(0.99, 0.005, "1 AU = average distance from Earth to the Sun", transform=ax.transAxes,
                ha="right", color="0.6", fontsize=10)

        handles = [Line2D([], [], color="gold", lw=3.5, label="Rocket's path"),
                   Line2D([], [], color="0.8", lw=1.2, label="Planet orbits"),
                   Line2D([], [], color="0.8", lw=5, ls=(0, (1, 1.5)), label="Where the planets move during the trip")]
        ax.legend(handles=handles, loc="lower left", facecolor=SPACE, edgecolor="0.4", labelcolor="white")

        fig.savefig(path, dpi=150, bbox_inches="tight", facecolor=fig.get_facecolor())
        plt.close(fig)


def transfer_3d(state_o, state_t, v_transfer, dep, tof_days, path, origin, target):
    """3D heliocentric view with the readability upgrades: dark background, direct labels,
    day markers, direction arrow, and dotted arcs showing where the planets move during the trip."""
    r_o, v_o = state_o
    r_t, v_t = state_t
    dt = tof_days * 86400
    co, ct = origin["color"], target["color"]
    o, t = origin["name"], target["name"]
    arr_date = dep + timedelta(days=int(round(tof_days)))

    arc = _track(r_o, v_transfer, dt, 200)
    orbit_o, orbit_t = _orbit_points(r_o, v_o), _orbit_points(r_t, v_t)
    move_o, move_t = _track(r_o, v_o, dt, 120), _track(r_t, v_t, dt, 120)
    o_launch, o_arrive, t_launch, t_arrive = move_o[0], move_o[-1], move_t[0], move_t[-1]
    lim = 1.3 * max(np.abs(orbit_o).max(), np.abs(orbit_t).max())

    with plt.rc_context(_STYLE):
        fig = plt.figure(figsize=(11, 9), facecolor=SPACE)
        ax = fig.add_subplot(projection="3d", facecolor=SPACE)
        ax.set_axis_off()

        ax.plot(*orbit_o.T, color=co, lw=1.2, alpha=0.8)
        ax.plot(*orbit_t.T, color=ct, lw=1.2, alpha=0.8)
        ax.plot(*move_o.T, color=co, lw=5, alpha=0.6, ls=(0, (1, 1.5)))
        ax.plot(*move_t.T, color=ct, lw=5, alpha=0.6, ls=(0, (1, 1.5)))
        ax.plot(*arc.T, color="gold", lw=3.5)
        ax.scatter(0, 0, 0, s=500, c="orange")

        mid = len(arc) // 2  # direction arrow
        ax.quiver(*arc[mid], *(arc[mid + 3] - arc[mid]), length=0.3, normalize=True,
                  color="gold", lw=3, arrow_length_ratio=0.6)

        for d in range(100, int(tof_days), 100):  # day markers
            if tof_days - d < 40:
                continue
            p = propagate(r_o, v_transfer, d * 86400, MU_SUN)[0] / AU
            u = np.array([p[0], p[1], 0.0]); u /= np.linalg.norm(u)
            ax.scatter(*p, s=40, c="white")
            ax.text(*(p - 0.15 * u), f"Day {d}", color="gold", ha="center", va="center", fontsize=11)

        ax.scatter(*o_launch, s=220, c=co, edgecolors="white", linewidths=1.5, depthshade=False)
        ax.scatter(*t_arrive, s=220, c=ct, edgecolors="white", linewidths=1.5, depthshade=False)
        ax.scatter(*t_launch, s=170, facecolors="none", edgecolors=ct, linewidths=2, depthshade=False)
        ax.scatter(*o_arrive, s=170, facecolors="none", edgecolors=co, linewidths=2, depthshade=False)

        def tag(p, text, size=12, weight="normal", d=0.5, alpha=1.0):
            u = np.array([p[0], p[1], 0.0]); u /= np.linalg.norm(u)  # push label away from the Sun
            ax.text(*(p + d * u), text, color="white", ha="center", va="center",
                    fontsize=size, fontweight=weight, alpha=alpha)

        ax.text(0, 0, -0.12 * lim, "Sun", color="orange", ha="center", fontsize=12)
        tag(o_launch, f"{o} at launch\n{dep:%b %d, %Y}", weight="bold")
        tag(t_arrive, f"{t} at arrival\n{arr_date:%b %d, %Y}", weight="bold")
        tag(t_launch, f"{t} when\nwe launch", size=11, alpha=0.75)
        tag(o_arrive, f"{o} when\nwe arrive", size=11, alpha=0.75)

        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-0.35 * lim, 0.35 * lim)
        ax.set_box_aspect((1, 1, 0.35), zoom=1.55)  # z kept to scale, as in the original
        ax.view_init(elev=38, azim=-62)

        fig.suptitle(f"How we get from {o} to {t}: a {tof_days:.0f}-day trip", color="white",
                     fontsize=18, fontweight="bold", y=0.93)
        fig.text(0.5, 0.88, f"Heliocentric ecliptic frame. We aim where {t} will be, not where it is now.",
                 ha="center", color="0.8", fontsize=12, style="italic")
        fig.text(0.98, 0.03, "1 AU = average distance from Earth to the Sun", ha="right", color="0.6", fontsize=10)

        handles = [Line2D([], [], color="gold", lw=3.5, label="Rocket's path"),
                   Line2D([], [], color="0.8", lw=1.2, label="Planet orbits"),
                   Line2D([], [], color="0.8", lw=5, ls=(0, (1, 1.5)), label="Where the planets move during the trip")]
        ax.legend(handles=handles, loc="lower left", facecolor=SPACE, edgecolor="0.4", labelcolor="white")

        fig.savefig(path, dpi=150, bbox_inches="tight", facecolor=fig.get_facecolor())
        plt.close(fig)


def animate_transfer(state_o, state_t, v_transfer, dep, tof_days, path, origin, target,
                     frames=120, fps=24, hold=24):
    """GIF of the rocket flying while both planets orbit. `path` should end in .gif."""
    r_o, v_o = state_o
    r_t, v_t = state_t
    dt = tof_days * 86400
    co, ct = origin["color"], target["color"]
    arc = _track(r_o, v_transfer, dt, frames)[:, :2]
    mo, mt = _track(r_o, v_o, dt, frames)[:, :2], _track(r_t, v_t, dt, frames)[:, :2]
    orbit_o, orbit_t = _orbit_points(r_o, v_o)[:, :2], _orbit_points(r_t, v_t)[:, :2]
    lim = 1.15 * max(np.abs(orbit_o).max(), np.abs(orbit_t).max())

    with plt.rc_context(_STYLE):
        fig, ax = _space_axes((7, 7), lim)
        ax.plot(*orbit_o.T, color=co, lw=1.2, alpha=0.6)
        ax.plot(*orbit_t.T, color=ct, lw=1.2, alpha=0.6)
        ax.plot(*arc.T, color="gold", lw=1, ls=":", alpha=0.5)  # preview of the route
        trail, = ax.plot([], [], color="gold", lw=3)
        p_o = ax.scatter([], [], s=200, c=co, ec="white", lw=1.5, zorder=6)
        p_t = ax.scatter([], [], s=200, c=ct, ec="white", lw=1.5, zorder=6)
        rocket = ax.scatter([], [], s=90, c="white", marker="D", zorder=7)
        ax.text(0.03, 0.97, f"{o_name(origin)}", transform=ax.transAxes, color=co, fontsize=13,
                fontweight="bold", va="top")
        ax.text(0.03, 0.93, f"{o_name(target)}", transform=ax.transAxes, color=ct, fontsize=13,
                fontweight="bold", va="top")
        clock = ax.text(0.5, 0.03, "", transform=ax.transAxes, ha="center", color="white", fontsize=14)

        def update(f):
            k = min(f, frames - 1)
            trail.set_data(arc[:k + 1, 0], arc[:k + 1, 1])
            p_o.set_offsets([mo[k]]); p_t.set_offsets([mt[k]]); rocket.set_offsets([arc[k]])
            day = tof_days * k / (frames - 1)
            clock.set_text(f"Day {day:.0f} of {tof_days:.0f}   |   {dep + timedelta(days=int(day)):%b %d, %Y}")
            return trail, p_o, p_t, rocket, clock

        anim = FuncAnimation(fig, update, frames=frames + hold, blit=False)  # `hold` = pause on the last frame
        anim.save(path, writer=PillowWriter(fps=fps), dpi=90, savefig_kwargs={"facecolor": SPACE})
        plt.close(fig)


def o_name(body):  # tiny helper so the animation legend matches the planet table
    return body["name"]

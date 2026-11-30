# Planetary Transfer Calculator

Finds the minimum-delta-v transfer between any two planets (Mercury to Neptune) in a departure date range, using real planetary state vectors from NASA JPL Horizons and a Lambert's problem solver.

## Run
```bash
pip install -r requirements.txt
python main.py
```
With no arguments the program prompts for the origin planet, the destination planet, and the earliest departure date (press Enter for today). You can also skip the prompts with flags:
```bash
python main.py --origin earth --target venus --start 2026-10-01
```
Options: `--end`, `--tof-min/--tof-max` (travel time bounds, days), `--dep-step/--tof-step` (grid resolution, days), `--out` (output folder). Anything not given defaults to one synodic period of departures and 0.5-2x the Hohmann travel time for that planet pair. The first run downloads data from Horizons (internet needed) and caches it in `data/`.

In Colab, use `%run main.py` (not `!python`) so the prompts work.

## Outputs (in `output/`, prefixed with the planet pair, e.g. `earth_mars_`)
- `porkchop.png` - departure date vs arrival date, filled by total delta-v, with travel-time lines
- `tof_vs_fuel.png` - travel time vs propellant fraction for every date pair
- `transfer_3d.png` - 3D view of the Sun, both planets' orbits and the transfer arc
- The optimal departure/arrival date, delta-v and propellant fraction are printed to the console

## How it works
| File          | Role                                                                                  |
| ------------- | ------------------------------------------------------------------------------------- |
| `config.py`   | constants and the planet table (GM values, radii, parking orbits, Horizons IDs, Isp)  |
| `windows.py`  | default departure window and travel-time range for any planet pair                    |
| `horizons.py` | downloads/caches heliocentric position + velocity from JPL Horizons                   |
| `kepler.py`   | Stumpff functions and universal-variable Kepler propagation                           |
| `lambert.py`  | Lambert solver (universal variables, bisection)                                       |
| `sweep.py`    | for each departure date x travel time: Lambert -> v_inf at both ends -> burns -> fuel |
| `plots.py`    | porkchop, travel-time-vs-fuel, and 3D plots                                           |
| `main.py`     | command-line entry point (prompts or flags) tying it together                         |

## Assumptions
- Departure from, and capture into, a circular parking orbit around each planet (altitudes in `config.py`; an elliptical capture orbit would lower delta-v, especially for the gas giants).
- Fuel = Tsiolkovsky propellant fraction at Isp = 450 s.
- Prograde, single-revolution, two-body (Sun-only) transfers; planets are patched-conic point masses.

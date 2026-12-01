# When's the cheapest time to leave for Mars?

Pick any two planets (Mercury through Neptune) and a range of departure dates, and this program finds the best day to leave. Earth to Mars is the worked example below. We measure the cost as **Δv**, the total change in velocity the engine has to supply (more Δv = more fuel). A transfer needs two burns:

- **Departure:** leave a circular orbit 300 km above the origin planet and head out onto the transfer orbit.
- **Capture:** at the other end, brake into a circular orbit 300 km above the target planet. Arrive too fast and this burn gets expensive.

The catch is that the answer depends on *when* you leave and *how long* you're willing to fly. So we try thousands of combinations of both. For each one we look up where the two planets really are (real position and velocity data from NASA's JPL Horizons), solve **Lambert's problem** to find the orbit that connects them in that much time, add up the two burns, and keep the best.

## Results

Here is Earth to Mars, searching departures from 2026-11-30 to early 2029.

[![porkchop](figures/earth_mars_porkchop.png)](figures/earth_mars_porkchop.png)

This is a **porkchop plot**. Every point is one trip: the x-axis is the day we leave Earth, the y-axis is the day we arrive at Mars, and the color is the total Δv (yellow is cheap). The dashed lines are trips of equal length. The star is the cheapest trip in the window. The two bright islands are two launch windows, about 26 months apart, because that is how often Earth and Mars line up. The left one is cut off by our start date, so the best trip we found is in the right-hand window.

|          | departure  | arrival    | travel time | total Δv  | propellant |
| -------- | ---------- | ---------- | ----------- | --------- | ---------- |
| Cheapest | 2028-11-25 | 2029-09-18 | 297 days    | 5.87 km/s | 73.5 %     |

Flying faster costs fuel. In the plot below, every dot is one trip, colored by when we leave. The black line is the cheapest option at each travel time, so it shows exactly what a shorter trip costs. Trimming the trip from 297 days to about 200 days takes the propellant from 73.5% to about 81%, or from 5.87 km/s to roughly 7.3 km/s. Trips much longer than the cheapest one cost more too, so the curve is a U shape with the star at the bottom.

[![travel time vs fuel](figures/earth_mars_tof_vs_fuel.png)](figures/earth_mars_tof_vs_fuel.png)

And here is the cheapest trip itself, drawn in 3D. The gold arc is the spacecraft's path. The circles mark where the planets are when we leave (Earth) and when we arrive (Mars), and the crosses mark where they are at the other end of the trip.

[![transfer](figures/earth_mars_transfer_3d.png)](figures/earth_mars_transfer_3d.png)

### A note on the outer planets

You can pick any pair, but the farther out you go, the stranger the answers get. Two things are going on:

- **Fuel use gets huge.** With a circular capture orbit, a trip to Saturn or Uranus needs more than 95% of the spacecraft's starting mass to be propellant. Real missions use gravity assists and smarter capture orbits instead.
- **The best trip is not the textbook one.** The minimum-energy (Hohmann) trip to Saturn would take about 2,200 days and about 14.3 km/s if every orbit lay flat in the same plane. Our Earth to Saturn run found 15.14 km/s over 3,414 days instead. That is not a bug. Saturn's orbit is tilted about 2.5° to Earth's, and the Hohmann geometry puts the two planets almost exactly opposite each other, where the plane of the transfer is poorly defined and the solver needs a big sideways burn. That is the dark diagonal stripe you can see on the porkchop plots (it's the thin dark slash just right of the star above). The cheapest trip ends up a little off that geometry, which makes it longer and costlier.

## How it works

`main.py` asks for the two planets and a start date (or takes them as flags), then calls everything else.

`config.py` has the planet table, `BODIES`. For each planet it stores the JPL Horizons ID, gravitational parameter, radius, parking-orbit altitude, distance from the Sun, and plot color. Adding a planet to the table is all it takes to make it selectable.

`windows.py` picks sensible search ranges so you don't have to.

- `period_days`: how long a planet takes to orbit the Sun.
- `synodic_days`: the time between launch opportunities. We search one full synodic period of departures.
- `hohmann_days`: the travel time of the minimum-energy transfer. We search from half to double this.
- `default_settings`: turns those into a departure window, a travel-time range, and step sizes.

`horizons.py` downloads real data.

- `fetch_ephemeris`: asks JPL Horizons for daily Sun-centered position and velocity, and caches the answer in `data/` so it only downloads once.
- `Ephemeris.at`: looks up a planet's position and velocity on a given day.

`kepler.py` moves things along orbits.

- `stumpff_c`, `stumpff_s`: helper functions that let one set of equations handle every orbit shape.
- `propagate`: given a position and velocity, where is the spacecraft after some time?
- `orbit_period`: how long one full orbit takes.

`lambert.py` solves **Lambert's problem**: given where we start, where we need to end up, and how long we have, what velocity do we need at the start (and what velocity do we arrive with)? We solve it with the universal-variable method and a bisection search. It reproduces a standard textbook example, and the analytic Hohmann speeds for an Earth to Saturn transfer.

`sweep.py` is where the **brute-force sweep** lives. There are two knobs (departure date and travel time) but no single target to aim at, so we just try every combination.

- `burn_dv`: the Δv to leave, or be captured into, a circular orbit given the speed left over after escaping the planet's gravity.
- `propellant_fraction`: turns Δv into the fraction of the spacecraft that must be fuel, using the rocket equation.
- `run_sweep`: for every departure date and travel time, look up both planets, solve Lambert, compute both burns, and store the results in a grid.
- `find_optimum`: the cell in that grid with the lowest total Δv.

`plots.py` draws the three figures: `porkchop`, `tof_vs_fuel`, and `transfer_3d`.

A few simplifications are worth knowing about:

- We only use circular parking orbits, and we capture into a circular orbit. A real mission would use an elliptical capture orbit, which is much cheaper. This matters most for the gas giants, where the numbers come out very large.
- The spacecraft only feels the Sun's gravity during the trip. Each planet's gravity only matters for the two burns (the "patched conic" approximation).
- Transfers go the same direction the planets orbit and make less than one full revolution around the Sun. There are no gravity assists.
- Fuel use assumes an engine with a specific impulse of 450 s (hydrogen and oxygen).
- Planet positions come from daily data, and we test dates and travel times on a grid, so the best date is only as precise as the step size. In tests on simulated orbits, finer steps barely changed the best Δv, but to zoom in anyway, rerun with a narrower window and smaller steps, for example `--start 2028-11-01 --end 2029-01-15 --tof-min 250 --tof-max 350 --dep-step 1 --tof-step 2`.

## Running it in Colab

```
!git clone https://github.com/josn3691/Planetary-Transfer-Calculator
%cd Planetary-Transfer-Calculator

!pip install -r requirements.txt
!rm -rf output
%run main.py

from IPython.display import Image, display
import glob

for f in sorted(glob.glob("output/*.png")):
    print(f)
    display(Image(f))
```

When you run it, a box appears asking for the origin planet, the destination planet, and the earliest departure date (press Enter for today). The first run for a given planet pair downloads data from JPL Horizons, which takes a few seconds.

To skip the prompts, pass the answers as flags instead:

```
%run main.py --origin earth --target mars --start 2026-11-30
```

Other options are `--end`, `--tof-min`, `--tof-max`, `--dep-step`, `--tof-step`, and `--out`. Anything you leave out gets a default based on the planet pair.

## Running it locally

```
pip install -r requirements.txt
python main.py
```

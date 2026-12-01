# When's the cheapest time to launch a rocket toward another planet?

Pick two planets and a range of departure dates, then the program finds the best day to leave. Below is an example finding Earth to Mars. **Δv**, the total change in velocity the engine has to supply (more Δv = more fuel), is used as out cost. For a standard transfer two burns are needed:

- **Departure:** puts the rocket in a circular orbit 300 km above the origin planet. Then, it launches itself toward the target planet
- **Capture:** At the target planet, brake into a circular orbit 300 km above the target planet. 

What we're sweeping for is figuring out when to leave and how long we're willing to fly. Each sweep looks through real NASA JPL Horizons location data, and solves **Lambert's problem** to find an orbit that links the two in that time frame. 

## Results

This example is from Earth to Mars, searching departures from 2026-11-30 to early 2029.

[![porkchop](figures/earth_mars_porkchop.png)](figures/earth_mars_porkchop.png)

This is a **porkchop plot**. The x-axis is the day we leave Earth, and the y-axis is the day we arrive at Mars. The color is the total Δv (yellow being cheapest). The dashed lines are trips of equal length. The star is the cheapest trip in the window. The two bright islands are two launch windows, about 26 months apart, as that's how long it takes for the two planets to be lined up. The left trip is cut off by our start date so the best trip we found is in the right-hand window.

|          | departure  | arrival    | travel time | total Δv  | propellant |
| -------- | ---------- | ---------- | ----------- | --------- | ---------- |
| Cheapest | 2028-11-25 | 2029-09-18 | 297 days    | 5.87 km/s | 73.5 %     |

Flying faster = more fuel. In the plot below every dot is a trip colored by departure date. The black line is the cheapest option at each travel time. Trimming the trip from 297 days to about 200 days takes the propellant from 73.5% to about 81%, or from 5.87 km/s to roughly 7.3 km/s. Trips much longer than the cheapest one cost more too due to their length. This leads to a curve that is a U shape with the optimal star at the bottom.

[![travel time vs fuel](figures/earth_mars_tof_vs_fuel.png)](figures/earth_mars_tof_vs_fuel.png)

This cheapest trip plotted in 3D. The gold arc is the spacecraft's path. The circles mark where the planets are when we leave (Earth) and when we arrive (Mars), and the crosses mark where they are at the other end of the trip.

[![transfer](figures/earth_mars_transfer_3d.png)](figures/earth_mars_transfer_3d.png)

## How it works

`main.py` asks for the two planets and a start date then calls everything else.

`config.py` has the planet table, `BODIES`. For each planet it stores the JPL Horizons ID, gravitational parameter, radius, parking-orbit altitude, distance from the Sun, and plot color. 

`windows.py` picks reasonable sweep ranges on its own

- `period_days`: how long a planet takes to orbit the Sun.
- `synodic_days`: the time between launch opportunities. 
- `hohmann_days`: the travel time of the minimum-energy transfer.
- `default_settings`: turns those into a departure window.

`horizons.py` downloads real data.

- `fetch_ephemeris`: asks JPL Horizons for daily Sun-centered position and velocity, and caches the answer in `data/` so it only downloads once.
- `Ephemeris.at`: looks up a planet's position and velocity on a given day.

`kepler.py` moves things along orbits.

- `stumpff_c`, `stumpff_s`: helper functions that let one set of equations handle every orbit shape.
- `propagate`: given a position and velocity.
- `orbit_period`: how long one full orbit takes.

`lambert.py` solves **Lambert's problem**: given where we start, where we need to end up, and how long we have, what velocity do we need at the start/what velocity do we arrive with? This is solved with the universal-variable method and a bisection search. 

`sweep.py` contains the actual sweep, it has no single target just departure date and travel time and tries every single combination. 

- `burn_dv`: the Δv to leave/be captured into and a circular orbit given the speed left over after escaping the planet's gravity.
- `propellant_fraction`: turns Δv into the fraction of the spacecraft that must be fuel using the rocket equation.
- `run_sweep`: for every departure date and travel time, look up both planets, solve Lambert, compute both burns, and store the results in a grid.
- `find_optimum`: the cell in that grid with the lowest total Δv.

`plots.py` draws the three plots: `porkchop`, `tof_vs_fuel`, and `transfer_3d`.

Simplifications we made:

- We use circular orbits for simplicity despite a real mission using elliptical captures
- The spacecraft only accounts for the Sun's gravity during the trip
- Transfers go the same direction the planets orbit and make less than one full revolution around the Sun. There are no gravity assists as that would make things way more complicated. (This will lead to extremely long times on far away planets, the math is right, just not the optimal approach)
- Fuel use = an engine with a specific impulse of 450 s (hydrogen and oxygen). 

## Running the code in Colab

```
!git clone https://github.com/josn3691/Planetary-Transfer-Calculator
%cd Planetary-Transfer-Calculator # Only need to run this section once

!pip install -r requirements.txt
!rm -rf output
%run main.py

from IPython.display import Image, display
import glob

for f in sorted(glob.glob("output/*.png")):
    print(f)
    display(Image(f))
```

When the code is ran a box appears asking for the origin planet, the destination planet, and the earliest departure date. 

You can skip the prompts by using flags instead:

```
%run main.py --origin earth --target mars --start 2026-11-30
```

Other options are `--end`, `--tof-min`, `--tof-max`, `--dep-step`, `--tof-step`, and `--out`

## Running it locally

```
pip install -r requirements.txt
python main.py
```

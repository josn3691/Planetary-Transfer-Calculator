"""Physical constants, planet table, and default engine settings (km, s, kg units)."""

# Gravitational parameter of the Sun [km^3/s^2]
MU_SUN = 1.32712440018e11 # used for every heliocentric (Sun-centered) orbit

AU = 149597870.7 # km
SUN_CENTER = "500@10" # JPL Horizons code for the Sun's center (heliocentric origin)

# Engine assumptions for converting delta-v into propellant use
ISP = 450.0 # specific impulse [s] (hydrogen/oxygen class engine)
G0 = 9.80665e-3 # standard gravity [km/s^2]

# Planet table, one entry per planet the user can pick:
# id       = JPL Horizons body ID
# mu       = planet gravitational parameter [km^3/s^2]
# radius   = equatorial radius [km]
# park_alt = altitude of the circular parking orbit used for the departure / capture burns [km]
# a_au     = mean distance from the Sun [AU] (only used to pick default search ranges)
# color    = color used for the planet in the plots
BODIES = {
    "mercury": dict(id="199", mu=22031.78,    radius=2439.7,   park_alt=300.0,    a_au=0.387, color="gray"),
    "venus":   dict(id="299", mu=324858.592,  radius=6051.8,   park_alt=300.0,    a_au=0.723, color="goldenrod"),
    "earth":   dict(id="399", mu=398600.4418, radius=6378.137, park_alt=300.0,    a_au=1.000, color="tab:blue"),
    "mars":    dict(id="499", mu=42828.375,   radius=3396.19,  park_alt=300.0,    a_au=1.524, color="tab:red"),
    "jupiter": dict(id="599", mu=126686534.0, radius=71492.0,  park_alt=100000.0, a_au=5.203, color="peru"),
    "saturn":  dict(id="699", mu=37931187.0,  radius=60268.0,  park_alt=100000.0, a_au=9.537, color="olive"),
    "uranus":  dict(id="799", mu=5793939.0,   radius=25559.0,  park_alt=50000.0,  a_au=19.19, color="c"),
    "neptune": dict(id="899", mu=6836529.0,   radius=24764.0,  park_alt=50000.0,  a_au=30.07, color="royalblue"),
}
for _key, _body in BODIES.items(): # Loops through every planet in the table
    _body["name"] = _key.capitalize() # Adds a display name ("earth" -> "Earth") used in prints and plot labels

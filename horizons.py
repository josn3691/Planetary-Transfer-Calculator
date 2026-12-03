
"""Download real state vectors (position + velocity) from NASA JPL Horizons."""

import json
import time
import urllib.error
import urllib.parse
import urllib.request

from datetime import date, datetime, timedelta
from pathlib import Path

import numpy as np

from config import SUN_CENTER

API_URL = "https://ssd.jpl.nasa.gov/api/horizons.api"
CACHE_DIR = Path(__file__).parent / "data"

MAX_RETRIES = 3
REQUEST_TIMEOUT = 60
STEP_SIZE = "1 d"


class Ephemeris:
    """Daily heliocentric state vectors for one body.

    Coordinates: Ecliptic J2000 / ICRF
    Position: km
    Velocity: km/s
    """

    def __init__(self, start, pos, vel):
        self.start = start
        self.pos = np.asarray(pos, dtype=float)
        self.vel = np.asarray(vel, dtype=float)

        if self.pos.ndim != 2 or self.pos.shape[1] != 3:
            raise ValueError("Position data must have shape (N, 3).")

        if self.vel.shape != self.pos.shape:
            raise ValueError("Position and velocity arrays must have matching shapes.")

        if len(self.pos) == 0:
            raise ValueError("Ephemeris data cannot be empty.")

        if not np.all(np.isfinite(self.pos)):
            raise ValueError("Position data contains invalid values.")

        if not np.all(np.isfinite(self.vel)):
            raise ValueError("Velocity data contains invalid values.")

    @property
    def end(self):
        return self.start + timedelta(days=len(self.pos) - 1)

    def at(self, day):
        """Return (r, v) on a given calendar day."""

        if isinstance(day, datetime):
            day = day.date()

        if not isinstance(day, date):
            raise TypeError("day must be a datetime.date or datetime.datetime.")

        i = (day - self.start).days

        if not 0 <= i < len(self.pos):
            raise ValueError(
                f"{day} is outside the downloaded range "
                f"{self.start}..{self.end}"
            )

        return self.pos[i], self.vel[i]


def _download(body, start, stop):
    """Download state vectors from NASA JPL Horizons."""

    params = {
        "format": "json",
        "COMMAND": f"'{body}'",
        "OBJ_DATA": "'NO'",
        "MAKE_EPHEM": "'YES'",
        "EPHEM_TYPE": "'VECTORS'",
        "CENTER": f"'{SUN_CENTER}'",
        "START_TIME": f"'{start.isoformat()}'",
        "STOP_TIME": f"'{stop.isoformat()}'",
        "STEP_SIZE": f"'{STEP_SIZE}'",
        "OUT_UNITS": "'KM-S'",
        "REF_PLANE": "'ECLIPTIC'",
        "REF_SYSTEM": "'ICRF'",
        "VEC_TABLE": "'2'",
        "CSV_FORMAT": "'YES'",
    }

    url = API_URL + "?" + urllib.parse.urlencode(params)

    for attempt in range(MAX_RETRIES):
        try:
            request = urllib.request.Request(
                url,
                headers={"User-Agent": "Planetary-Transfer-Calculator/1.0"}
            )

            with urllib.request.urlopen(
                request, timeout=REQUEST_TIMEOUT
            ) as resp:
                response = json.load(resp)

            if "result" not in response:
                raise RuntimeError(
                    f"Horizons API returned an error: "
                    f"{response.get('error', response)}"
                )

            return response["result"]

        except (urllib.error.URLError, TimeoutError) as exc:
            if attempt == MAX_RETRIES - 1:
                raise RuntimeError(
                    f"Failed to download Horizons data for body {body} "
                    f"after {MAX_RETRIES} attempts."
                ) from exc

            wait = 2 ** attempt
            print(f"  Request failed. Retrying in {wait} seconds...")
            time.sleep(wait)


def _parse(text):
    """Parse Horizons CSV state-vector response."""

    if "$$SOE" not in text or "$$EOE" not in text:
        raise RuntimeError(
            "Horizons returned no usable data:\n" + text[:500]
        )

    block = text.split("$$SOE", 1)[1].split("$$EOE", 1)[0]

    rows = [
        line.split(",")
        for line in block.strip().splitlines()
        if line.strip()
    ]

    if not rows:
        raise RuntimeError("Horizons returned an empty state-vector dataset.")

    try:
        data = np.array(
            [[float(value.strip()) for value in row[2:8]] for row in rows],
            dtype=float
        )
    except (ValueError, IndexError) as exc:
        raise RuntimeError(
            "Unable to parse Horizons state-vector data."
        ) from exc

    if data.ndim != 2 or data.shape[1] != 6:
        raise RuntimeError(
            f"Expected six state-vector values per row; got {data.shape}."
        )

    if not np.all(np.isfinite(data)):
        raise RuntimeError("Horizons data contains NaN or infinite values.")

    return data[:, :3], data[:, 3:]


def fetch_ephemeris(body, start, stop):
    """Daily heliocentric states for body from start to stop (inclusive).

    Data is cached locally to avoid repeated API requests.
    """

    if isinstance(start, datetime):
        start = start.date()

    if isinstance(stop, datetime):
        stop = stop.date()

    if not isinstance(start, date) or not isinstance(stop, date):
        raise TypeError("start and stop must be datetime.date objects.")

    if start > stop:
        raise ValueError("Start date must be before or equal to stop date.")

    CACHE_DIR.mkdir(parents=True, exist_ok=True)

    cache = CACHE_DIR / f"{body}_{start}_{stop}.json"

    text = None

    # Attempt to load cached data.
    if cache.exists():
        try:
            cached = json.loads(cache.read_text())
            text = cached["result"]

            # Validate cached response before using it.
            if not isinstance(text, str):
                raise ValueError("Invalid cached response format.")

            print(f"  Using cached Horizons data for body {body}")

        except (json.JSONDecodeError, KeyError, ValueError, OSError):
            print("  Cache invalid or corrupted. Downloading fresh data...")
            text = None

    # Download fresh data when cache is unavailable.
    if text is None:
        print(
            f"  Downloading Horizons data for body {body}: "
            f"{start} -> {stop}"
        )

        text = _download(body, start, stop)

        # Validate before saving.
        _parse(text)

        # Save atomically to avoid partially written cache files.
        temporary_cache = cache.with_suffix(".tmp")
        temporary_cache.write_text(
            json.dumps({"result": text})
        )
        temporary_cache.replace(cache)

    pos, vel = _parse(text)

    expected_days = (stop - start).days + 1

    if len(pos) != expected_days:
        raise RuntimeError(
            f"Expected {expected_days} daily observations, "
            f"but received {len(pos)}."
        )

    return Ephemeris(start, pos, vel)

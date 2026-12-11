# Single_Object_Schedule.py: Generates a one-line-per-night observing schedule
# for a single custom celestial object over consecutive observing nights.
#
# Sections:
# - fail
# - parse_float
# - parse_iso_date
# - is_valid_time
# - load_configuration
# - load_custom_objects
# - select_custom_object
# - sun_bounds
# - night_bounds
# - calculate_variable_phase
# - calculate_moon_altitude
# - calculate_moon_metrics
# - calculate_night_schedule
# - format_time_local
# - format_signed_degrees
# - format_report
# - build_parser
# - save_report
# - main

from __future__ import annotations

import argparse
import calendar
import json
import math
import re
import sys
import warnings
from dataclasses import dataclass
from datetime import date, datetime, time, timedelta
from pathlib import Path
from typing import NoReturn

import astropy.units as u
import numpy as np
import pytz
from astroplan import FixedTarget, Observer
from astroplan.exceptions import TargetAlwaysUpWarning, TargetNeverUpWarning
from astropy.coordinates import AltAz, EarthLocation, GeocentricTrueEcliptic, SkyCoord, get_body, get_sun
from astropy.time import Time
from astropy.utils import iers
from dotenv import dotenv_values

BASE_DIR = Path(__file__).resolve().parent
GRID_POINTS = 360  # Astroplan sampling grid matching Messier_Objects_v3.py
DEFAULT_ALTITUDE_LIMIT = 30.0  # Default minimum altitude in degrees
DEFAULT_NIGHTS = 7  # Default number of consecutive observing nights
FLOAT_PATTERN = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")  # Strict finite float syntax
DATE_PATTERN = re.compile(r"^(\d{4})-(\d{2})-(\d{2})$")  # Strict YYYY-MM-DD date format


@dataclass(frozen=True)
class TargetRecord:
    target: FixedTarget
    t0_hjd_utc: float | None
    period_days: float | None
    t0_text: str | None
    period_text: str | None


@dataclass(frozen=True)
class NightSchedule:
    session_date: date
    visible: bool
    sun_set_time: Time
    moon_alt_sunset_deg: float
    sun_rise_time: Time
    moon_alt_sunrise_deg: float
    first_time: Time | None = None
    transit_time: Time | None = None
    last_time: Time | None = None
    first_phase: float | None = None
    last_phase: float | None = None
    moon_illumination_pct: float | None = None
    moon_separation_deg: float | None = None


# --- fail ---
# Prints a clear error explanation to stderr and terminates with a non-zero exit code.
def fail(message: str) -> NoReturn:
    """
    Writes an error message to stderr and exits the program with status 1.

    Args:
        message: Human-readable explanation of the failure.
    """
    print(f"Error: {message}", file=sys.stderr)
    sys.exit(1)


# --- parse_float ---
# Validates numeric syntax and finiteness before converting a string to float.
def parse_float(raw_value: str, field_name: str) -> float:
    """
    Parses a string into a finite float or exits with a clear error message.

    Args:
        raw_value: String representation of a number.
        field_name: Label used in error output if validation fails.

    Returns:
        The parsed finite float value.
    """
    text = raw_value.strip()
    if not FLOAT_PATTERN.match(text):
        fail(f"Invalid numeric value for {field_name}: '{raw_value}'.")
    value = float(text)
    if not math.isfinite(value):
        fail(f"Value for {field_name} must be finite: '{raw_value}'.")
    return value


# --- parse_iso_date ---
# Validates a YYYY-MM-DD calendar date string without falling back on parse errors.
def parse_iso_date(raw_date: str) -> date:
    """
    Parses a strict YYYY-MM-DD date string into a date object.

    Args:
        raw_date: Date string in YYYY-MM-DD format.

    Returns:
        The corresponding calendar date.
    """
    text = raw_date.strip()
    match = DATE_PATTERN.match(text)
    if match is None:
        fail(f"Invalid start date '{raw_date}'. Expected YYYY-MM-DD format.")
    year = int(match.group(1))
    month = int(match.group(2))
    day = int(match.group(3))
    if not 1 <= month <= 12:
        fail(f"Invalid month in start date '{raw_date}'.")
    max_day = calendar.monthrange(year, month)[1]
    if not 1 <= day <= max_day:
        fail(f"Invalid day in start date '{raw_date}'.")
    return date(year, month, day)


# --- is_valid_time ---
# Checks whether an Astropy Time value is scalar, unmasked, and finite.
def is_valid_time(value: object) -> bool:
    """
    Determines whether an Astropy Time object represents a usable scalar instant.

    Args:
        value: Candidate time object returned by Astroplan or Astropy.

    Returns:
        True if value is a finite, unmasked scalar Time instance.
    """
    return (
        isinstance(value, Time)
        and value.isscalar
        and not bool(np.any(value.mask))
        and bool(np.isfinite(value.jd))
    )


# --- load_configuration ---
# Reads and validates observing-site parameters from the .env file beside this script.
def load_configuration(env_path: Path) -> tuple[Observer, float]:
    """
    Loads site coordinates, timezone, optional site name, and altitude limit from .env.

    Args:
        env_path: Path to the .env configuration file.

    Returns:
        Tuple of (Observer, altitude_limit_deg).
    """
    if not env_path.is_file():
        fail(f"Configuration file not found: {env_path}")

    raw_values = dotenv_values(env_path)
    cleaned: dict[str, str] = {}
    for key in ("LATITUDE", "LONGITUDE", "ALTITUDE", "TIMEZONE", "ALTITUDE_LIMIT", "SITE_NAME"):
        raw = raw_values.get(key)
        cleaned[key] = raw.split("#", 1)[0].strip() if raw is not None else ""

    for required_key in ("LATITUDE", "LONGITUDE", "ALTITUDE", "TIMEZONE"):
        if not cleaned[required_key]:
            fail(f"Missing required setting '{required_key}' in {env_path}.")

    latitude = parse_float(cleaned["LATITUDE"], "LATITUDE")
    longitude = parse_float(cleaned["LONGITUDE"], "LONGITUDE")
    altitude = parse_float(cleaned["ALTITUDE"], "ALTITUDE")
    altitude_limit = (
        parse_float(cleaned["ALTITUDE_LIMIT"], "ALTITUDE_LIMIT")
        if cleaned["ALTITUDE_LIMIT"]
        else DEFAULT_ALTITUDE_LIMIT
    )

    if not -90.0 <= latitude <= 90.0:
        fail(f"LATITUDE must be between -90 and 90 degrees (got {latitude}).")
    if not -180.0 <= longitude <= 180.0:
        fail(f"LONGITUDE must be between -180 and 180 degrees (got {longitude}).")
    if not 0.0 <= altitude_limit <= 90.0:
        fail(f"ALTITUDE_LIMIT must be between 0 and 90 degrees (got {altitude_limit}).")

    timezone_name = cleaned["TIMEZONE"]
    if timezone_name not in pytz.all_timezones_set:
        fail(
            f"Invalid TIMEZONE '{timezone_name}' in {env_path}. "
            "Use a valid IANA timezone name (e.g., America/Los_Angeles)."
        )

    site_name = cleaned["SITE_NAME"] or "Unnamed site"
    location = EarthLocation.from_geodetic(
        lon=longitude * u.deg,
        lat=latitude * u.deg,
        height=altitude * u.m,
    )
    observer = Observer(location=location, timezone=timezone_name, name=site_name)
    return observer, altitude_limit


# --- load_custom_objects ---
# Loads and validates the JSON array of custom objects beside this script.
def load_custom_objects(custom_path: Path) -> list[dict[str, object]]:
    """
    Reads custom_objects.json and verifies it is a non-empty list of object dictionaries.

    Args:
        custom_path: Path to custom_objects.json.

    Returns:
        List of validated raw object dictionaries.
    """
    if not custom_path.is_file():
        fail(f"Custom objects file not found: {custom_path}")

    parsed = json.loads(custom_path.read_text(encoding="utf-8"))
    if not isinstance(parsed, list) or not parsed:
        fail(f"{custom_path.name} must contain a non-empty JSON list.")

    records: list[dict[str, object]] = []
    for index, entry in enumerate(parsed, start=1):
        if not isinstance(entry, dict):
            fail(f"Entry {index} in {custom_path.name} is not a JSON object.")
        for required_key in ("name", "ra", "dec"):
            value = entry.get(required_key)
            if not isinstance(value, str) or not value.strip():
                fail(f"Entry {index} in {custom_path.name} is missing a non-empty '{required_key}' string.")
        records.append(entry)
    return records


# --- select_custom_object ---
# Resolves a single named object from custom_objects.json and validates optional T0/P ephemeris.
def select_custom_object(records: list[dict[str, object]], object_name: str) -> TargetRecord:
    """
    Finds an object by case-insensitive exact name and constructs its FixedTarget and ephemeris.

    Args:
        records: List of entries loaded from custom_objects.json.
        object_name: Requested target name.

    Returns:
        TargetRecord containing the FixedTarget and optional T0/P values.
    """
    query = object_name.strip().casefold()
    matches = [entry for entry in records if str(entry["name"]).strip().casefold() == query]
    if not matches:
        fail(
            f"Object '{object_name}' was not found in custom_objects.json. "
            "Run with --list to display available objects."
        )
    if len(matches) > 1:
        fail(f"Multiple entries match '{object_name}' in custom_objects.json.")

    entry = matches[0]
    name = str(entry["name"]).strip()
    ra_text = str(entry["ra"]).strip()
    dec_text = str(entry["dec"]).strip()
    coord = SkyCoord(ra_text, dec_text, unit=(u.hourangle, u.deg), frame="icrs")
    if not np.all(np.isfinite([coord.ra.deg, coord.dec.deg])):
        fail(f"Object '{name}' has non-finite coordinates.")

    raw_t0 = entry.get("T0")
    raw_p = entry.get("P")
    t0_text = str(raw_t0).strip() if raw_t0 is not None else ""
    p_text = str(raw_p).strip() if raw_p is not None else ""

    if bool(t0_text) != bool(p_text):
        fail(f"Object '{name}' must define both 'T0' and 'P', or neither.")

    t0_hjd_utc: float | None = None
    period_days: float | None = None
    if t0_text and p_text:
        t0_hjd_utc = parse_float(t0_text, f"{name} T0")
        period_days = parse_float(p_text, f"{name} P")
        if period_days <= 0.0:
            fail(f"Period P for '{name}' must be greater than zero (got {period_days}).")

    return TargetRecord(
        target=FixedTarget(coord=coord, name=name),
        t0_hjd_utc=t0_hjd_utc,
        period_days=period_days,
        t0_text=t0_text or None,
        period_text=p_text or None,
    )


# --- sun_bounds ---
# Computes 0-degree horizon sunset and next-morning sunrise for one session date.
def sun_bounds(observer: Observer, session_date: date) -> tuple[Time, Time]:
    """
    Calculates evening sunset and following sunrise at the 0-degree horizon for a session date.

    Args:
        observer: Configured Astroplan Observer.
        session_date: Local calendar date of the preceding noon.

    Returns:
        Tuple of (sun_set_time, sun_rise_time).
    """
    local_noon = observer.timezone.localize(datetime.combine(session_date, time(12)), is_dst=None)
    sun_set = observer.sun_set_time(
        Time(local_noon), which="next", horizon=0.0 * u.deg, n_grid_points=GRID_POINTS
    )
    if not is_valid_time(sun_set):
        fail(f"No 0-degree sunset for {session_date}; this site/date is unsupported.")
    if sun_set.to_datetime(timezone=observer.timezone).date() != session_date:
        fail(f"Sunset does not fall on local session date {session_date}.")

    sun_rise = observer.sun_rise_time(
        sun_set, which="next", horizon=0.0 * u.deg, n_grid_points=GRID_POINTS
    )
    if not is_valid_time(sun_rise) or not sun_set < sun_rise:
        fail(f"No 0-degree sunrise for session date {session_date}; this site/date is unsupported.")
    return sun_set, sun_rise


# --- night_bounds ---
# Computes astronomical twilight boundaries and local solar midnight for one session date.
def night_bounds(observer: Observer, session_date: date) -> tuple[Time, Time, Time]:
    """
    Calculates evening twilight end, solar midnight, and morning twilight start for a session date.

    The session date corresponds to the local calendar date of the preceding noon.

    Args:
        observer: Configured Astroplan Observer.
        session_date: Local calendar date of the evening starting the session.

    Returns:
        Tuple of (evening_twilight_end, solar_midnight, morning_twilight_start).
    """
    local_noon = observer.timezone.localize(datetime.combine(session_date, time(12)), is_dst=None)
    evening = observer.twilight_evening_astronomical(
        Time(local_noon), which="next", n_grid_points=GRID_POINTS
    )
    if not is_valid_time(evening):
        fail(f"No evening astronomical twilight for {session_date}; this site/date is unsupported.")
    if evening.to_datetime(timezone=observer.timezone).date() != session_date:
        fail(f"Evening astronomical twilight does not fall on local session date {session_date}.")

    morning = observer.twilight_morning_astronomical(
        evening, which="next", n_grid_points=GRID_POINTS
    )
    if not is_valid_time(morning) or not evening < morning:
        fail(f"No morning astronomical twilight for session date {session_date}; this site/date is unsupported.")

    solar_midnight_jd = (evening.jd + morning.jd) / 2.0
    solar_midnight = Time(solar_midnight_jd, format="jd", scale="utc", location=observer.location)
    return evening, solar_midnight, morning


# --- calculate_variable_phase ---
# Computes variable-star orbital phase using heliocentric light-travel time in HJD_UTC.
def calculate_variable_phase(
    astro_time: Time,
    coord: SkyCoord,
    observer: Observer,
    t0_hjd_utc: float,
    period_days: float,
) -> float:
    """
    Computes photometric phase in [0, 1) for an instant using an HJD_UTC ephemeris.

    Args:
        astro_time: Instant at which to evaluate phase.
        coord: Target sky coordinates.
        observer: Observing site for heliocentric light-travel correction.
        t0_hjd_utc: Reference epoch in HJD_UTC.
        period_days: Period in days.

    Returns:
        Phase wrapped to [0, 1).
    """
    light_travel_time = astro_time.light_travel_time(
        coord, kind="heliocentric", location=observer.location
    )
    event_hjd_utc = (astro_time.utc + light_travel_time).jd
    return float(((event_hjd_utc - t0_hjd_utc) / period_days) % 1.0)


# --- calculate_moon_altitude ---
# Computes the Moon's topocentric altitude in degrees at a specified instant.
def calculate_moon_altitude(astro_time: Time, observer: Observer) -> float:
    """
    Calculates topocentric altitude of the Moon at astro_time in degrees.

    Args:
        astro_time: Evaluation time.
        observer: Observing site.

    Returns:
        Moon altitude in degrees (negative when below the horizon).
    """
    altaz_frame = AltAz(obstime=astro_time, location=observer.location)
    moon_altaz = get_body("moon", astro_time, observer.location).transform_to(altaz_frame)
    altitude_deg = float(moon_altaz.alt.to_value(u.deg))
    if not math.isfinite(altitude_deg):
        fail(f"Could not calculate finite Moon altitude at {astro_time.iso}.")
    return altitude_deg


# --- calculate_moon_metrics ---
# Computes lunar illumination percentage and topocentric angular separation from the target.
def calculate_moon_metrics(
    astro_time: Time,
    coord: SkyCoord,
    observer: Observer,
) -> tuple[float, float]:
    """
    Calculates Moon illuminated percentage and topocentric separation from target at astro_time.

    Args:
        astro_time: Evaluation time (midpoint of the target's First-Last window).
        coord: Target sky coordinates.
        observer: Observing site.

    Returns:
        Tuple of (illumination_percent, separation_degrees).
    """
    ecliptic_frame = GeocentricTrueEcliptic(obstime=astro_time)
    sun_ecliptic = get_sun(astro_time).transform_to(ecliptic_frame)
    moon_ecliptic = get_body("moon", astro_time).transform_to(ecliptic_frame)
    phase_angle_deg = (moon_ecliptic.lon - sun_ecliptic.lon).wrap_at(360 * u.deg).to_value(u.deg)
    illumination_pct = float((1.0 - np.cos(np.deg2rad(phase_angle_deg))) / 2.0 * 100.0)

    altaz_frame = AltAz(obstime=astro_time, location=observer.location)
    target_altaz = coord.transform_to(altaz_frame)
    moon_altaz = get_body("moon", astro_time, observer.location).transform_to(altaz_frame)
    separation_deg = float(target_altaz.separation(moon_altaz).to_value(u.deg))
    return illumination_pct, separation_deg


# --- calculate_night_schedule ---
# Evaluates target visibility, First/Transit/Last times, phases, and Moon metrics for one night.
def calculate_night_schedule(
    observer: Observer,
    record: TargetRecord,
    altitude_limit_deg: float,
    session_date: date,
) -> NightSchedule:
    """
    Calculates one row of the multi-night schedule for the given session date.

    Args:
        observer: Configured Astroplan Observer.
        record: Target and optional variable-star ephemeris.
        altitude_limit_deg: Minimum observable altitude in degrees.
        session_date: Local session date anchored at the preceding noon.

    Returns:
        NightSchedule containing visibility flag and computed nightly quantities.
    """
    sun_set, sun_rise = sun_bounds(observer, session_date)
    moon_alt_sunset = calculate_moon_altitude(sun_set, observer)
    moon_alt_sunrise = calculate_moon_altitude(sun_rise, observer)
    evening, solar_midnight, morning = night_bounds(observer, session_date)
    target = record.target

    transit_time = observer.target_meridian_transit_time(
        solar_midnight, target, which="nearest", n_grid_points=GRID_POINTS
    )
    if not is_valid_time(transit_time) or not evening <= transit_time <= morning:
        next_transit = observer.target_meridian_transit_time(
            evening, target, which="next", n_grid_points=GRID_POINTS
        )
        if is_valid_time(next_transit) and next_transit <= morning:
            transit_time = next_transit

    transit_in_window = is_valid_time(transit_time) and evening <= transit_time <= morning
    alt_evening = float(observer.altaz(evening, target).alt.to_value(u.deg))
    alt_morning = float(observer.altaz(morning, target).alt.to_value(u.deg))
    key_altitudes = [alt_evening, alt_morning]
    if transit_in_window:
        key_altitudes.append(float(observer.altaz(transit_time, target).alt.to_value(u.deg)))

    if not all(math.isfinite(alt) for alt in key_altitudes):
        fail(f"Could not calculate finite altitudes for {target.name} on {session_date}.")

    if not any(alt >= altitude_limit_deg for alt in key_altitudes):
        return NightSchedule(
            session_date=session_date,
            visible=False,
            sun_set_time=sun_set,
            moon_alt_sunset_deg=moon_alt_sunset,
            sun_rise_time=sun_rise,
            moon_alt_sunrise_deg=moon_alt_sunrise,
        )

    horizon = altitude_limit_deg * u.deg
    evening_visible = alt_evening >= altitude_limit_deg
    morning_visible = alt_morning >= altitude_limit_deg

    if evening_visible and morning_visible:
        first_time = evening
        last_time = morning
    else:
        # Select the meridian passage governing this night's rise/set crossing.
        if transit_in_window:
            passage_transit = transit_time
        elif evening_visible:
            passage_transit = observer.target_meridian_transit_time(
                evening, target, which="previous", n_grid_points=GRID_POINTS
            )
        else:
            passage_transit = observer.target_meridian_transit_time(
                morning, target, which="next", n_grid_points=GRID_POINTS
            )
        if not is_valid_time(passage_transit):
            fail(f"Could not calculate meridian transit for {target.name} on {session_date}.")

        if evening_visible:
            first_time = evening
        else:
            rise_time = observer.target_rise_time(
                passage_transit, target, which="previous", horizon=horizon, n_grid_points=GRID_POINTS
            )
            if not is_valid_time(rise_time):
                fail(f"Could not calculate rise time above {altitude_limit_deg:g} deg for {target.name} on {session_date}.")
            first_time = evening if rise_time < evening else rise_time

        if morning_visible:
            last_time = morning
        else:
            set_time = observer.target_set_time(
                passage_transit, target, which="next", horizon=horizon, n_grid_points=GRID_POINTS
            )
            if not is_valid_time(set_time):
                fail(f"Could not calculate set time below {altitude_limit_deg:g} deg for {target.name} on {session_date}.")
            last_time = morning if set_time > morning else set_time

    display_transit = transit_time if (transit_in_window and first_time <= transit_time <= last_time) else None

    first_phase: float | None = None
    last_phase: float | None = None
    if record.t0_hjd_utc is not None and record.period_days is not None:
        first_phase = calculate_variable_phase(
            first_time, target.coord, observer, record.t0_hjd_utc, record.period_days
        )
        last_phase = calculate_variable_phase(
            last_time, target.coord, observer, record.t0_hjd_utc, record.period_days
        )

    window_midpoint_jd = (first_time.jd + last_time.jd) / 2.0
    window_midpoint = Time(window_midpoint_jd, format="jd", scale="utc", location=observer.location)
    moon_illum_pct, moon_sep_deg = calculate_moon_metrics(window_midpoint, target.coord, observer)

    return NightSchedule(
        session_date=session_date,
        visible=True,
        sun_set_time=sun_set,
        moon_alt_sunset_deg=moon_alt_sunset,
        sun_rise_time=sun_rise,
        moon_alt_sunrise_deg=moon_alt_sunrise,
        first_time=first_time,
        transit_time=display_transit,
        last_time=last_time,
        first_phase=first_phase,
        last_phase=last_phase,
        moon_illumination_pct=moon_illum_pct,
        moon_separation_deg=moon_sep_deg,
    )


# --- format_time_local ---
# Formats an Astropy Time as local wall-clock time without a date.
def format_time_local(astro_time: Time | None, observer: Observer) -> str:
    """
    Converts an Astropy Time to 'HH:MM:SS TZ' in the observer's timezone, or empty string if None.

    Args:
        astro_time: Event time or None.
        observer: Observer providing the local timezone.

    Returns:
        Formatted local time string, or an empty string.
    """
    if astro_time is None:
        return ""
    return astro_time.to_datetime(timezone=observer.timezone).strftime("%H:%M:%S %Z")


# --- format_signed_degrees ---
# Formats an angle in degrees as a signed integer with units.
def format_signed_degrees(angle_deg: float) -> str:
    """
    Rounds an angle to the nearest integer degree with an explicit + or - sign.

    Args:
        angle_deg: Angle in degrees.

    Returns:
        Signed integer degree string such as '+25 deg' or '-70 deg'.
    """
    return f"{int(round(angle_deg)):+d} deg"


# --- format_report ---
# Formats the object/site header and aligned one-line-per-night schedule table.
def format_report(
    observer: Observer,
    record: TargetRecord,
    altitude_limit_deg: float,
    schedules: list[NightSchedule],
) -> str:
    """
    Builds the complete plain-text report containing header metadata and per-night rows.

    Args:
        observer: Configured Astroplan Observer.
        record: Selected target record.
        altitude_limit_deg: Minimum observable altitude in degrees.
        schedules: Ordered per-night schedule results.

    Returns:
        Formatted multi-line report text.
    """
    target = record.target
    lines = [
        f"Object: {target.name} | RA {target.coord.ra.to_string(unit=u.hourangle)} | "
        f"Dec {target.coord.dec.to_string(unit=u.deg, alwayssign=True)}",
    ]
    if record.t0_text is not None and record.period_text is not None:
        lines.append(f"Ephemeris: T0 = {record.t0_text} HJD_UTC | P = {record.period_text} d")
    lines.extend(
        [
            f"Site: {observer.name or 'Unnamed site'} | "
            f"Lat {observer.location.lat.deg:.4f}, Lon {observer.location.lon.deg:.4f} | "
            f"Elevation {observer.location.height.to_value(u.m):g} m | {observer.timezone.zone}",
            f"Visibility criteria: Altitude >= {altitude_limit_deg:g} deg; Sun <= -18 deg",
            "",
        ]
    )

    header = (
        f"{'Date':<10}  {'Sun Set':<13}  {'Moon Alt':>8}  {'Sun Rise':<13}  {'Moon Alt':>8}  "
        f"{'First':<13}  {'Transit':<13}  {'Last':<13}  "
        f"{'1st Ph':>6}  {'Last Ph':>7}  {'Moon%':>5}  {'Moon Sep':>8}"
    )
    lines.append(header)
    lines.append("=" * len(header))

    for row in schedules:
        date_text = row.session_date.isoformat()
        sun_set_text = format_time_local(row.sun_set_time, observer)
        moon_alt_sunset_text = format_signed_degrees(row.moon_alt_sunset_deg)
        sun_rise_text = format_time_local(row.sun_rise_time, observer)
        moon_alt_sunrise_text = format_signed_degrees(row.moon_alt_sunrise_deg)
        site_prefix = (
            f"{date_text:<10}  {sun_set_text:<13}  {moon_alt_sunset_text:>8}  "
            f"{sun_rise_text:<13}  {moon_alt_sunrise_text:>8}"
        )
        if not row.visible:
            lines.append(site_prefix)
            continue

        first_text = format_time_local(row.first_time, observer)
        transit_text = format_time_local(row.transit_time, observer)
        last_text = format_time_local(row.last_time, observer)
        first_phase_text = f"{row.first_phase:.2f}" if row.first_phase is not None else ""
        last_phase_text = f"{row.last_phase:.2f}" if row.last_phase is not None else ""
        moon_pct_text = f"{row.moon_illumination_pct:.0f}%" if row.moon_illumination_pct is not None else ""
        moon_sep_text = f"{row.moon_separation_deg:.0f} deg" if row.moon_separation_deg is not None else ""

        lines.append(
            f"{site_prefix}  {first_text:<13}  {transit_text:<13}  {last_text:<13}  "
            f"{first_phase_text:>6}  {last_phase_text:>7}  {moon_pct_text:>5}  {moon_sep_text:>8}"
        )

    return "\n".join(lines)


# --- build_parser ---
# Builds the CLI argument parser with clear option descriptions and usage examples.
def build_parser() -> argparse.ArgumentParser:
    """
    Creates the command-line argument parser with detailed help text and examples.

    Returns:
        Configured ArgumentParser instance.
    """
    epilog = (
        "Examples:\n"
        "  List available objects in custom_objects.json:\n"
        "    python Single_Object_Schedule.py --list\n\n"
        "  Schedule the next 7 nights starting tonight (default):\n"
        "    python Single_Object_Schedule.py -o MG1-1995959\n\n"
        "  Schedule 14 consecutive nights starting on a specific session date:\n"
        "    python Single_Object_Schedule.py -o \"TZ Boo\" -s 2026-12-15 -n 14\n\n"
        "Notes:\n"
        "  - Site settings are loaded from .env beside this script.\n"
        "  - Targets (and optional T0/P ephemerides in HJD_UTC/days) come from custom_objects.json.\n"
        "  - Each row is labeled by its session date (local date of the preceding noon).\n"
        "  - Sun Set / Sun Rise use the 0 deg horizon; Moon Alt columns show Moon altitude at those times.\n"
        "  - Moon% and Moon Sep are calculated at the midpoint of each night's First-Last window.\n"
        "  - Reports are printed to the console and saved under output/."
    )
    parser = argparse.ArgumentParser(
        prog="Single_Object_Schedule.py",
        description=(
            "Generate a one-line-per-night astronomical observing schedule for a single object "
            "from custom_objects.json over consecutive nights."
        ),
        epilog=epilog,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-o",
        "--object",
        dest="object_name",
        metavar="NAME",
        help="Exact object name from custom_objects.json (case-insensitive). Required unless --list is used.",
    )
    parser.add_argument(
        "-s",
        "--start",
        dest="start_date",
        metavar="YYYY-MM-DD",
        help="First local session date in YYYY-MM-DD format (default: today's local date at the observatory).",
    )
    parser.add_argument(
        "-n",
        "--nights",
        type=int,
        default=DEFAULT_NIGHTS,
        metavar="COUNT",
        help=f"Number of consecutive nights to schedule (integer >= 1, default: {DEFAULT_NIGHTS}).",
    )
    parser.add_argument(
        "--list",
        action="store_true",
        dest="list_objects",
        help="List all objects in custom_objects.json (noting those with T0/P) and exit.",
    )
    return parser


# --- save_report ---
# Writes the generated report to a timestamped file inside the output/ directory.
def save_report(report_text: str, object_name: str, observer: Observer) -> Path:
    """
    Saves the formatted schedule report under output/ with a timestamped filename.

    Args:
        report_text: Complete report text to write.
        object_name: Name of the scheduled object.
        observer: Observer supplying the local timezone for the filename timestamp.

    Returns:
        Path to the newly written report file.
    """
    output_dir = BASE_DIR / "output"
    output_dir.mkdir(exist_ok=True)
    safe_name = "".join(ch if ch.isalnum() else "_" for ch in object_name)[:60]
    timestamp = datetime.now(observer.timezone).strftime("%Y%m%d_%H%M%S")
    output_path = output_dir / f"Single_Object_Schedule_{safe_name}_{timestamp}.txt"
    output_path.write_text(report_text + "\n", encoding="utf-8")
    return output_path


# --- main ---
# Parses CLI arguments, loads site and target data, computes nightly rows, and writes output.
def main(argv: list[str] | None = None) -> int:
    """
    Entry point for the single-object multi-night observing schedule CLI.

    Args:
        argv: Optional list of CLI argument strings (defaults to sys.argv[1:]).

    Returns:
        Process exit code (0 on success).
    """
    parser = build_parser()
    args = parser.parse_args(argv)

    records = load_custom_objects(BASE_DIR / "custom_objects.json")

    if args.list_objects:
        for entry in records:
            name = str(entry["name"]).strip()
            has_ephemeris = bool(str(entry.get("T0", "")).strip() and str(entry.get("P", "")).strip())
            marker = "  [T0/P]" if has_ephemeris else ""
            print(f"{name}{marker}")
        return 0

    if not args.object_name:
        fail("Missing required option -o/--object. Run with --help for usage or --list to see available objects.")

    if args.nights < 1:
        fail(f"--nights must be at least 1 (got {args.nights}).")

    observer, altitude_limit_deg = load_configuration(BASE_DIR / ".env")
    record = select_custom_object(records, args.object_name)

    if args.start_date is not None:
        start_date = parse_iso_date(args.start_date)
    else:
        start_date = datetime.now(observer.timezone).date()

    with warnings.catch_warnings(), iers.conf.set_temp("auto_max_age", None):
        warnings.simplefilter("ignore", TargetAlwaysUpWarning)
        warnings.simplefilter("ignore", TargetNeverUpWarning)

        schedules = [
            calculate_night_schedule(
                observer,
                record,
                altitude_limit_deg,
                start_date + timedelta(days=offset),
            )
            for offset in range(args.nights)
        ]

    report_text = format_report(observer, record, altitude_limit_deg, schedules)
    print(report_text)
    output_path = save_report(report_text, record.target.name, observer)
    print(f"\nResults written to {output_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

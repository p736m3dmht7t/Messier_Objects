# test_single_object_schedule.py: Unit tests for Single_Object_Schedule.py
# verifying configuration validation, target selection, astronomical calculations,
# formatting rules, and CLI output behavior using offline IERS data.
#
# Sections:
# - ScheduleTests

from __future__ import annotations

import contextlib
import io
import json
import tempfile
import unittest
from datetime import date
from pathlib import Path
from unittest.mock import patch

import astropy.units as u
from astroplan import Observer
from astropy.coordinates import EarthLocation, get_sun
from astropy.time import Time
from astropy.utils import iers

import Single_Object_Schedule as schedule
import Messier_Objects_v3 as v3


# --- ScheduleTests ---
# Exercises Single_Object_Schedule.py against offline Earth-rotation data and v3 reference values.
class ScheduleTests(unittest.TestCase):
    """Test suite for Single_Object_Schedule.py."""

    # --- setUpClass ---
    # Configures bundled offline IERS data and a shared reference observer.
    @classmethod
    def setUpClass(cls) -> None:
        """Disables IERS network downloads and constructs the reference La Ventana observer."""
        cls.iers_download = iers.conf.set_temp("auto_download", False)
        cls.iers_download.__enter__()
        cls.iers_age = iers.conf.set_temp("auto_max_age", None)
        cls.iers_age.__enter__()
        cls.observer = Observer(
            location=EarthLocation.from_geodetic(
                lon=-116.977853 * u.deg,
                lat=33.242014 * u.deg,
                height=500.0 * u.m,
            ),
            timezone="America/Los_Angeles",
            name="Unnamed site",
        )

    # --- tearDownClass ---
    # Restores IERS configuration after offline tests complete.
    @classmethod
    def tearDownClass(cls) -> None:
        """Restores Astropy IERS settings."""
        cls.iers_age.__exit__(None, None, None)
        cls.iers_download.__exit__(None, None, None)

    # --- test_load_configuration_valid_and_defaults ---
    # Checks .env parsing with inline comments and optional SITE_NAME / ALTITUDE_LIMIT.
    def test_load_configuration_valid_and_defaults(self) -> None:
        """Verifies valid .env loading including inline comments without leading spaces."""
        with tempfile.TemporaryDirectory() as directory:
            env_path = Path(directory) / ".env"
            env_path.write_text(
                "LATITUDE=33.242014          # Latitude\n"
                "LONGITUDE=-116.977853       # Longitude\n"
                "ALTITUDE=500                # Meters\n"
                "TIMEZONE=America/Los_Angeles# IANA zone\n",
                encoding="utf-8",
            )
            observer, limit = schedule.load_configuration(env_path)
            self.assertAlmostEqual(observer.location.lat.deg, 33.242014)
            self.assertAlmostEqual(observer.location.lon.deg, -116.977853)
            self.assertEqual(observer.timezone.zone, "America/Los_Angeles")
            self.assertEqual(observer.name, "Unnamed site")
            self.assertEqual(limit, 30.0)

            env_path.write_text(
                "SITE_NAME=La Ventana # Custom site\n"
                "LATITUDE=33.242014\n"
                "LONGITUDE=-116.977853\n"
                "ALTITUDE=500\n"
                "TIMEZONE=America/Los_Angeles\n"
                "ALTITUDE_LIMIT=25\n",
                encoding="utf-8",
            )
            named_observer, custom_limit = schedule.load_configuration(env_path)
            self.assertEqual(named_observer.name, "La Ventana")
            self.assertEqual(custom_limit, 25.0)

    # --- test_load_configuration_errors_exit ---
    # Verifies invalid or missing .env settings exit cleanly with explanatory stderr output.
    def test_load_configuration_errors_exit(self) -> None:
        """Ensures missing files, bad coordinates, and invalid timezones exit with status 1."""
        with tempfile.TemporaryDirectory() as directory:
            missing = Path(directory) / ".env"
            stderr = io.StringIO()
            with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit) as ctx:
                schedule.load_configuration(missing)
            self.assertEqual(ctx.exception.code, 1)
            self.assertIn("Configuration file not found", stderr.getvalue())

            bad_cases = [
                ("LATITUDE=95\nLONGITUDE=-116\nALTITUDE=500\nTIMEZONE=America/Los_Angeles\n", "LATITUDE"),
                ("LATITUDE=33\nLONGITUDE=-116\nALTITUDE=500\nTIMEZONE=Mars/Olympus\n", "Invalid TIMEZONE"),
                ("LATITUDE=abc\nLONGITUDE=-116\nALTITUDE=500\nTIMEZONE=America/Los_Angeles\n", "Invalid numeric value"),
            ]
            for content, expected_text in bad_cases:
                env_path = Path(directory) / ".env"
                env_path.write_text(content, encoding="utf-8")
                stderr = io.StringIO()
                with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit) as ctx:
                    schedule.load_configuration(env_path)
                self.assertEqual(ctx.exception.code, 1)
                self.assertIn(expected_text, stderr.getvalue())

    # --- test_select_custom_object_valid_and_errors ---
    # Checks case-insensitive target selection and strict validation of T0/P pairs.
    def test_select_custom_object_valid_and_errors(self) -> None:
        """Verifies valid custom object resolution and error exits for missing or partial ephemeris."""
        records: list[dict[str, object]] = [
            {
                "name": "MG1-1995959",
                "ra": "21h39m57.794s",
                "dec": "+03d04m31.10s",
                "T0": "2461212.871585",
                "P": "0.586593",
            },
            {
                "name": "Algol",
                "ra": "03h08m10.13s",
                "dec": "+40d57m20.3s",
            },
            {
                "name": "BrokenStar",
                "ra": "10h00m00s",
                "dec": "+10d00m00s",
                "T0": "2460000.0",
            },
            {
                "name": "ZeroPeriod",
                "ra": "10h00m00s",
                "dec": "+10d00m00s",
                "T0": "2460000.0",
                "P": "0.0",
            },
        ]

        variable = schedule.select_custom_object(records, "mg1-1995959")
        self.assertEqual(variable.target.name, "MG1-1995959")
        self.assertEqual(variable.t0_text, "2461212.871585")
        self.assertEqual(variable.period_text, "0.586593")

        plain = schedule.select_custom_object(records, "algol")
        self.assertIsNone(plain.t0_hjd_utc)
        self.assertIsNone(plain.period_days)

        for name, expected in [
            ("NotInFile", "not found"),
            ("BrokenStar", "both 'T0' and 'P'"),
            ("ZeroPeriod", "greater than zero"),
        ]:
            stderr = io.StringIO()
            with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit) as ctx:
                schedule.select_custom_object(records, name)
            self.assertEqual(ctx.exception.code, 1)
            self.assertIn(expected, stderr.getvalue())

    # --- test_parse_iso_date_validation ---
    # Confirms strict YYYY-MM-DD validation without silent coercion.
    def test_parse_iso_date_validation(self) -> None:
        """Validates exact ISO calendar date parsing and rejects malformed dates."""
        self.assertEqual(schedule.parse_iso_date("2026-12-07"), date(2026, 12, 7))
        for bad_date in ("2026-2-7", "2026-13-01", "2026-02-30", "today"):
            stderr = io.StringIO()
            with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit) as ctx:
                schedule.parse_iso_date(bad_date)
            self.assertEqual(ctx.exception.code, 1)

    # --- test_schedule_matches_v3_reference_night ---
    # Cross-checks First, Transit, Last, phases, and Moon metrics against Messier_Objects_v3.py output.
    def test_schedule_matches_v3_reference_night(self) -> None:
        """Confirms exact agreement with v3 reference values for MG1-1995959 and MG1B-609967 on 2026-12-07."""
        records = schedule.load_custom_objects(schedule.BASE_DIR / "custom_objects.json")

        evening_target = schedule.select_custom_object(records, "MG1-1995959")
        evening, solar_midnight, morning = schedule.night_bounds(self.observer, date(2026, 12, 7))
        row = schedule.calculate_night_schedule(self.observer, evening_target, 30.0, date(2026, 12, 7))
        self.assertTrue(row.visible)
        self.assertLess(row.sun_set_time, evening)
        self.assertGreater(row.sun_rise_time, morning)
        self.assertAlmostEqual(
            self.observer.altaz(row.sun_set_time, get_sun(row.sun_set_time)).alt.to_value(u.deg),
            0.0,
            delta=0.2,
        )
        self.assertAlmostEqual(
            self.observer.altaz(row.sun_rise_time, get_sun(row.sun_rise_time)).alt.to_value(u.deg),
            0.0,
            delta=0.2,
        )
        self.assertEqual(schedule.format_time_local(row.first_time, self.observer), "18:08:37 PST")
        self.assertIsNone(row.transit_time)
        self.assertEqual(schedule.format_time_local(row.last_time, self.observer), "20:04:40 PST")
        self.assertAlmostEqual(row.first_phase, 0.33, places=2)
        self.assertAlmostEqual(row.last_phase, 0.46, places=2)

        window_mid = Time(
            (row.first_time.jd + row.last_time.jd) / 2.0,
            format="jd",
            scale="utc",
            location=self.observer.location,
        )
        _, v3_moon_pct = v3.get_moon_phase(window_mid)
        v3_moon_sep = v3.calculate_moon_separation(window_mid, evening_target.target.coord, self.observer)
        self.assertAlmostEqual(row.moon_illumination_pct, v3_moon_pct, places=6)
        self.assertAlmostEqual(row.moon_separation_deg, v3_moon_sep, places=6)

        self.assertEqual(schedule.format_signed_degrees(18.4), "+18 deg")
        self.assertEqual(schedule.format_signed_degrees(-72.6), "-73 deg")
        self.assertEqual(schedule.format_signed_degrees(-0.2), "+0 deg")

        transit_target = schedule.select_custom_object(records, "MG1B-609967")
        transit_row = schedule.calculate_night_schedule(self.observer, transit_target, 30.0, date(2026, 12, 7))
        self.assertTrue(transit_row.visible)
        self.assertEqual(schedule.format_time_local(transit_row.first_time, self.observer), "20:44:44 PST")
        expected_transit = self.observer.target_meridian_transit_time(
            solar_midnight, transit_target.target, which="nearest", n_grid_points=schedule.GRID_POINTS
        )
        self.assertAlmostEqual((transit_row.transit_time - expected_transit).to_value(u.s), 0.0, delta=0.1)
        self.assertIn(schedule.format_time_local(transit_row.transit_time, self.observer), ("00:27:41 PST", "00:27:42 PST"))
        self.assertEqual(schedule.format_time_local(transit_row.last_time, self.observer), "04:10:39 PST")
        self.assertAlmostEqual(transit_row.first_phase, 0.95, places=2)
        self.assertAlmostEqual(transit_row.last_phase, 0.44, places=2)

    # --- test_non_visible_night_populates_sun_and_moon_columns ---
    # Checks that a non-visible session still prints Sun Set/Rise and Moon Alt while leaving target columns blank.
    def test_non_visible_night_populates_sun_and_moon_columns(self) -> None:
        """Verifies non-visible nights populate the four Sun/Moon columns and omit target columns."""
        records = schedule.load_custom_objects(schedule.BASE_DIR / "custom_objects.json")
        record = schedule.select_custom_object(records, "MG1-1995959")
        row = schedule.calculate_night_schedule(self.observer, record, 30.0, date(2027, 1, 3))
        self.assertFalse(row.visible)
        self.assertIsNone(row.moon_illumination_pct)
        self.assertIsNone(row.moon_separation_deg)

        report = schedule.format_report(self.observer, record, 30.0, [row])
        last_line = report.splitlines()[-1]
        expected_prefix = (
            f"2027-01-03  {schedule.format_time_local(row.sun_set_time, self.observer):<13}  "
            f"{schedule.format_signed_degrees(row.moon_alt_sunset_deg):>8}  "
            f"{schedule.format_time_local(row.sun_rise_time, self.observer):<13}  "
            f"{schedule.format_signed_degrees(row.moon_alt_sunrise_deg):>8}"
        )
        self.assertEqual(last_line, expected_prefix)
        self.assertNotIn("%", last_line)

    # --- test_object_without_ephemeris_leaves_phases_blank ---
    # Verifies objects without T0/P omit the Ephemeris line and leave phase columns blank.
    def test_object_without_ephemeris_leaves_phases_blank(self) -> None:
        """Ensures non-variable custom objects omit ephemeris header and phase cells."""
        records = schedule.load_custom_objects(schedule.BASE_DIR / "custom_objects.json")
        record = schedule.select_custom_object(records, "Algol")
        row = schedule.calculate_night_schedule(self.observer, record, 30.0, date(2026, 12, 7))
        self.assertTrue(row.visible)
        self.assertIsNone(row.first_phase)
        self.assertIsNone(row.last_phase)

        report = schedule.format_report(self.observer, record, 30.0, [row])
        self.assertNotIn("Ephemeris:", report)
        data_line = report.splitlines()[-1]
        self.assertIn("2026-12-07", data_line)
        self.assertIn("deg", data_line)

    # --- test_missing_twilight_exits_with_error ---
    # Confirms polar sites lacking astronomical twilight exit cleanly with an explanation.
    def test_missing_twilight_exits_with_error(self) -> None:
        """Ensures missing astronomical twilight causes a clean exit rather than silent failure."""
        polar_observer = Observer(
            location=EarthLocation.from_geodetic(0.0 * u.deg, 80.0 * u.deg, 0.0 * u.m),
            timezone="UTC",
            name="Arctic",
        )
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit) as ctx:
            schedule.night_bounds(polar_observer, date(2026, 6, 21))
        self.assertEqual(ctx.exception.code, 1)
        self.assertIn("No evening astronomical twilight", stderr.getvalue())

        sun_stderr = io.StringIO()
        with contextlib.redirect_stderr(sun_stderr), self.assertRaises(SystemExit) as ctx:
            schedule.sun_bounds(polar_observer, date(2026, 6, 21))
        self.assertEqual(ctx.exception.code, 1)
        self.assertIn("No 0-degree sunset", sun_stderr.getvalue())

    # --- test_cli_list_and_report_output ---
    # Exercises the CLI entry point for --list and report generation with file saving.
    def test_cli_list_and_report_output(self) -> None:
        """Verifies --list output and full CLI report generation into output/."""
        with tempfile.TemporaryDirectory() as directory:
            temp_dir = Path(directory)
            (temp_dir / ".env").write_text(
                "SITE_NAME=La Ventana\n"
                "LATITUDE=33.242014\n"
                "LONGITUDE=-116.977853\n"
                "ALTITUDE=500\n"
                "TIMEZONE=America/Los_Angeles\n"
                "ALTITUDE_LIMIT=30\n",
                encoding="utf-8",
            )
            (temp_dir / "custom_objects.json").write_text(
                json.dumps(
                    [
                        {
                            "name": "MG1-1995959",
                            "ra": "21h39m57.794s",
                            "dec": "+03d04m31.10s",
                            "T0": "2461212.871585",
                            "P": "0.586593",
                        },
                        {
                            "name": "Algol",
                            "ra": "03h08m10.13s",
                            "dec": "+40d57m20.3s",
                        },
                    ]
                ),
                encoding="utf-8",
            )

            with patch.object(schedule, "BASE_DIR", temp_dir):
                list_out = io.StringIO()
                with contextlib.redirect_stdout(list_out):
                    code = schedule.main(["--list"])
                self.assertEqual(code, 0)
                self.assertIn("MG1-1995959  [T0/P]", list_out.getvalue())
                self.assertIn("Algol\n", list_out.getvalue())

                run_out = io.StringIO()
                with contextlib.redirect_stdout(run_out):
                    code = schedule.main(["-o", "MG1-1995959", "-s", "2026-12-07", "-n", "2"])
                self.assertEqual(code, 0)
                saved_files = list((temp_dir / "output").glob("Single_Object_Schedule_MG1_1995959_*.txt"))
                self.assertEqual(len(saved_files), 1)
                saved_text = saved_files[0].read_text(encoding="utf-8")
                self.assertIn("Object: MG1-1995959", saved_text)
                self.assertIn("Ephemeris: T0 = 2461212.871585 HJD_UTC | P = 0.586593 d", saved_text)
                self.assertIn("2026-12-07", saved_text)
                self.assertIn("2026-12-08", saved_text)


if __name__ == "__main__":
    unittest.main()

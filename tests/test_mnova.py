import unittest

from chem_lab.mnova import measurements, validate_regions


def spectrum(values, *, start=3, step=-1, frequency=300, nucleus="1H"):
    return {
        "values": values,
        "x_start_ppm": start,
        "x_step_ppm": step,
        "frequency_mhz": frequency,
        "nucleus": nucleus,
    }


def region(label, lower, upper, **metadata):
    return {"label": label, "from": lower, "to": upper, **metadata}


class IntegrationTests(unittest.TestCase):
    def test_constant_signal_uses_requested_off_grid_bounds(self):
        result = measurements(spectrum([2, 2, 2, 2]), [
            region("Within one sample interval", 0.25, 0.75),
            region("Across samples", 2.75, 0.75),
        ])
        narrow, wide = result["integrals"]
        self.assertAlmostEqual(narrow["raw_area_intensity_ppm"], 1)
        self.assertAlmostEqual(wide["raw_area_intensity_ppm"], 4)
        self.assertEqual((wide["from"], wide["to"]), (2.75, 0.75))
        self.assertIn("linear interpolation", result["integration_method"])

    def test_triangular_signal_preserves_signed_area(self):
        values = [0, 1, 2, 1, 0]
        bounds = [region("Across the apex", -0.5, 1.5)]
        for sign in (1, -1):
            with self.subTest(sign=sign):
                result = measurements(spectrum([sign * value for value in values], start=2), bounds)
                # Apex at 0 ppm, intensity 2; integrate triangles/trapezoids
                # independently from -0.5 to 0 (0.875) and 0 to 1.5 (1.875).
                self.assertAlmostEqual(result["integrals"][0]["raw_area_intensity_ppm"], sign * 2.75)
                self.assertIsNone(result["integrals"][0]["normalized_protons"])

    def test_decimal_terminal_bound_snaps_to_measured_axis(self):
        series = spectrum([2] * 10, start=1.1, step=-0.1)
        row, = measurements(series, [region("Reviewed endpoint", 0.2, 0.4)])["integrals"]
        self.assertAlmostEqual(row["raw_area_intensity_ppm"], 0.4)
        self.assertEqual(row["from"], 0.2)
        for lower, upper in ((0.199999, 0.4), (0.19999999999999998, 0.2)):
            with self.subTest(lower=lower, upper=upper):
                with self.assertRaisesRegex(ValueError, "outside the measured axis"):
                    measurements(series, [region("Outside", lower, upper)])

    def test_zero_ppm_peak_axis_start_and_integration_bound_are_valid(self):
        values = [0] * 6 + [3] + [0] * 6
        result = measurements(spectrum(values, start=6), [region("Half peak", 0, 1)])
        peak, = result["peaks"]
        self.assertEqual(peak["ppm"], 0)
        self.assertEqual(result["integrals"][0]["raw_area_intensity_ppm"], 1.5)
        self.assertEqual(result["point_spacing_hz"], 300)
        negative_axis = measurements(spectrum([1, 1, 1, 1], start=0), [])
        self.assertEqual(negative_axis["axis_ppm_max"], 0)

    def test_proton_normalization_preserves_raw_areas_and_nonanalyte_roles(self):
        regions = [
            region("Reference", 0, 1, role="analyte", protons=2),
            region("Analyte", 1, 3, role="analyte"),
            region("Residual solvent", 3, 4, role="solvent"),
            region("Unresolved", 4, 5),
        ]
        result = measurements(spectrum([2] * 6, start=5), regions, normalize="Reference")
        self.assertEqual(result["normalization_region"], "Reference")
        self.assertEqual([row["raw_area_intensity_ppm"] for row in result["integrals"]], [2, 4, 2, 2])
        self.assertEqual([row["normalized_protons"] for row in result["integrals"]], [2, 4, None, None])

    def test_rejects_unjustified_normalization(self):
        for metadata in ({"role": "solvent", "protons": 2}, {"role": "analyte"}):
            with self.subTest(metadata=metadata):
                with self.assertRaisesRegex(ValueError, "positive-area analyte region"):
                    measurements(spectrum([1] * 4), [region("Reference", 0, 1, **metadata)], "Reference")
        ref = region("Reference", 0, 1, role="analyte", protons=2)
        for intensity in (0, -1):
            with self.subTest(intensity=intensity):
                with self.assertRaisesRegex(ValueError, "positive-area analyte region"):
                    measurements(spectrum([intensity] * 4), [ref], "Reference")
        for invalid in (False, "", "  ", 0):
            with self.subTest(invalid=invalid):
                with self.assertRaisesRegex(ValueError, "nonempty integration region label"):
                    measurements(spectrum([1] * 4), [ref], invalid)

    def test_carbon_areas_remain_unnormalized(self):
        carbon = spectrum([2] * 4, nucleus="13C")
        carbon_region = region("Carbon signal", 0, 1, role="analyte")
        result = measurements(carbon, [carbon_region])
        self.assertEqual(result["integrals"][0]["raw_area_intensity_ppm"], 2)
        self.assertIsNone(result["integrals"][0]["normalized_protons"])
        with self.assertRaisesRegex(ValueError, "only available for 1H"):
            measurements(carbon, [carbon_region], normalize="Carbon signal")
        with self.assertRaisesRegex(ValueError, "only normalize 1H"):
            measurements(carbon, [{**carbon_region, "protons": 1}])

    def test_overlap_rejected_even_for_out_of_order_bounds_and_regions(self):
        bad_regions = [
            region("High", 3, 2),
            region("Low", 1, 0),
            region("Middle", 0.5, 2.5),
        ]
        with self.assertRaisesRegex(ValueError, "Overlapping"):
            validate_regions(bad_regions, "1H")
        with self.assertRaisesRegex(ValueError, "outside the measured axis"):
            measurements(spectrum([1] * 4), [region("Outside", -0.01, 1)])

    def test_invalid_labels_bounds_and_proton_counts_are_rejected(self):
        good = region("Reference", 0, 1, role="analyte")
        for key, values in (
            ("label", ("", " ", False, 0, None, ["Reference"])),
            ("from", (None, False, float("nan"), float("inf"), 10**400, "0")),
            ("protons", (None, True, 0, -1, float("nan"), float("inf"), 10**400, "2")),
            ("role", (None, ["analyte"], "candidate")),
        ):
            for value in values:
                with self.subTest(key=key, value=value):
                    with self.assertRaises(ValueError):
                        validate_regions([{**good, key: value}], "1H")
        with self.assertRaisesRegex(ValueError, "finite ppm"):
            validate_regions([{"label": "Missing lower bound", "to": 1}], "1H")
        with self.assertRaisesRegex(ValueError, "unique nonempty label"):
            validate_regions([good, region("Reference", 1, 2)], "1H")

    def test_invalid_nucleus_frequency_axis_and_intensities_are_rejected(self):
        good = spectrum([0, 1, 0, 0])
        cases = [
            {"nucleus": None}, {"nucleus": "19F"}, {"nucleus": True},
            {"frequency_mhz": 0}, {"frequency_mhz": -1}, {"frequency_mhz": False},
            {"frequency_mhz": float("nan")}, {"frequency_mhz": float("inf")},
            {"frequency_mhz": "300"},
            {"x_step_ppm": 0}, {"x_step_ppm": 1}, {"x_step_ppm": True},
            {"x_step_ppm": float("nan")}, {"x_step_ppm": -float("inf")},
            {"x_step_ppm": -1e-20, "x_start_ppm": 3},
            {"x_step_ppm": -1e308, "x_start_ppm": 0, "frequency_mhz": 0.5},
            {"x_start_ppm": False}, {"x_start_ppm": float("nan")},
            {"x_start_ppm": float("inf")},
            {"values": [0, 1, False, 0]}, {"values": [0, 1, float("nan"), 0]},
            {"values": [0, 1, float("inf"), 0]}, {"values": [0, 1, "0", 0]},
            {"values": [0, 1, 0]}, {"values": [[0, 1], [0, 1]]},
        ]
        for update in cases:
            with self.subTest(update=update):
                with self.assertRaises(ValueError):
                    measurements({**good, **update}, [])
        del good["x_start_ppm"]
        with self.assertRaisesRegex(ValueError, "requires nucleus, values, ppm axis"):
            measurements(good, [])


if __name__ == "__main__":
    unittest.main()

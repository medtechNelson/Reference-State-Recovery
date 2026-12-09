"""Fast checks for the Route 1 and Route 3 simulation entry points."""
import contextlib
import io
import math
import unittest

from reference_state_recovery import route1, route3


class ReplicateValidationTests(unittest.TestCase):
    def test_route1_rejects_nonpositive_replicates(self):
        for count in (0, -1):
            with self.subTest(count=count), self.assertRaisesRegex(
                ValueError, "replicates must be a positive integer"
            ):
                route1.simulate(replicates=count)

    def test_route1_cli_rejects_zero_replicates(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as error:
            route1.main(["--replicates", "0"])
        self.assertEqual(error.exception.code, 2)

    def test_route3_rejects_nonpositive_replicates(self):
        for count in (0, -1):
            with self.subTest(count=count), self.assertRaisesRegex(
                ValueError, "replicates must be a positive integer"
            ):
                route3.simulate(replicates=count)

    def test_route3_cli_rejects_zero_replicates(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as error:
            route3.main(["--replicates", "0"])
        self.assertEqual(error.exception.code, 2)


class SimulationSmokeTests(unittest.TestCase):
    def test_route1_returns_finite_errors(self):
        result = route1.simulate(seed=7, replicates=1)
        self.assertEqual(set(result["results_by_visit_count"]), {"3", "4", "6"})
        for run in result["results_by_visit_count"].values():
            self.assertTrue(math.isfinite(run["median_relative_reference_error"]))
            self.assertTrue(math.isfinite(run["p90_relative_reference_error"]))

    def test_route3_identifies_state_with_four_independent_channels(self):
        result = route3.simulate(seed=11, replicates=2)
        full_rank = result["results_by_channel_count"]["4"]
        self.assertEqual(full_rank["median_remaining_dimension"], 0.0)
        self.assertEqual(full_rank["fraction_fully_identified"], 1.0)


if __name__ == "__main__":
    unittest.main()

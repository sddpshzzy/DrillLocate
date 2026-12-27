"""Regression tests with invented grades and anonymous sample IDs."""

import importlib.util
import json
import subprocess
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

from benchmark import batch_brute, chain, direct, validate
from drilllocate import Sample, Task, joint_value, two_batch
from drilllocate.__main__ import readings, samples

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "examples"


def make(rows, **kwargs):
    return Task(
        [Sample(*r) for r in rows],
        **dict(dict(start=0, length=5, count=2, threshold=30, cap=100), **kwargs),
    )


class Geometry(unittest.TestCase):
    def test_equality_is_success(self):
        p = make([("one", 0, 10, 30)]).plan()
        self.assertTrue(p["inclusion_minimal"])
        self.assertEqual(p["median_queries"], 1)

    def test_below_by_a_decimal(self):
        t = make([("A", 0, 10, "29.9999999999999999999")])
        self.assertFalse(t.plan()["exists"])
        self.assertEqual(t.advance()["status"], "unresolved")

    def test_shared_parent_with_both_outside_pieces(self):
        t = make([("A", 0, 12, 50)], start=1)
        self.assertEqual(t.cuts("A"), [0, 1, 6, 11, 12])
        self.assertEqual(t.minimum(0, 2), 40)
        self.assertEqual(t.advance({"A": [100, 20, 60, 100]})["window"], 1)

    def test_nonminimal_prefers_single(self):
        t = make([("B", 5, 10, 0), ("A", 0, 5, 45)])
        p = t.plan()
        self.assertFalse(p["inclusion_minimal"])
        self.assertTrue(p["exists"])
        self.assertEqual(p["witness"], (0, 1))
        self.assertEqual(p["static_cost"], 0)

    def test_two_witnesses_choose_cheaper(self):
        t = make([("A", 0, 10, 30, 10), ("B", 10, 20, 30, 1)], count=4)
        self.assertEqual(t.plan()["static_ids"], ("B",))
        self.assertEqual(t.plan()["static_cost"], direct(t)[-3])

    def test_one_parent_three_boundaries(self):
        t = make([("A", 0, 20, 30, 7)], count=4)
        self.assertEqual(t.plan()["static_ids"], ("A",))
        self.assertEqual(t.advance({"A": [10, 20, 70, 20]})["window"], 2)

    def test_bad_data(self):
        for bad in [
            [("A", 0, 5, 30), ("B", 6, 10, 30)],
            [("A", 0, 6, 30), ("B", 5, 10, 20)],
            [("A", 0, 5, 30), ("A", 5, 10, 30)],
            [("A", 0, 10, 101)],
            [("A", 0, 10, "nan")],
            [("A", 0, 10, 40, -1)],
            [("A", 0, 0, 10)],
            [],
        ]:
            with self.subTest(inputs=bad), self.assertRaises(ValueError):
                make(bad)

    def test_outside_samples_do_not_create_internal_queries(self):
        t = make([("X", 1, 8, 25), ("Y", 8, 13, 48), ("Z", 13, 19, 40)], start=5)
        self.assertEqual(t.ids, ("Y",))

    def test_exact_upper_coarse_endpoint(self):
        t = make([("A", 0, 10, 40)], delta_pct=10)
        self.assertEqual(t.advance({"A": [40, 48]})["grade_lower"], 48)
        with self.assertRaises(ValueError):
            t.advance({"A": [40, "48.0001"]})


class Routes(unittest.TestCase):
    def setUp(self):
        self.task = Task(
            samples(DATA / "chain.csv"),
            start=0,
            length=5,
            count=7,
            threshold=30,
            cap=100,
        )

    def test_exact_routes(self):
        for policy, file, fee in [
            ("median", "done", 3),
            ("static", "static", 6),
            ("two", "two", 4),
        ]:
            r = self.task.advance(readings(DATA / (file + ".json")), policy)
            self.assertEqual((r["from_m"], r["grade_lower"], r["spent"]), (25, 40, fee))

    def test_partial_and_extra_batches(self):
        for d in [{"S2": [20, 40]}, {"S4": [20]}, {"S4": [20, 41]}, {"S4": [-1, 61]}]:
            with self.assertRaises(ValueError):
                self.task.advance(d)
        with self.assertRaises(ValueError):
            self.task.advance({"S1": [20, 40]}, "static")

    def test_branch(self):
        self.assertEqual(
            self.task.advance({"S4": [20, 40]})["cuts"], {"S6": [27.5, 30, 32.5]}
        )
        self.assertEqual(
            self.task.advance({"S4": [40, 20]})["cuts"], {"S2": [7.5, 10, 12.5]}
        )

    def test_terminal_gap_and_zero_fee(self):
        self.assertEqual(two_batch([7, 10, 11])[0], 21)
        for fees in [
            [0, 3, 1, 0],
            [8, 0, 0, 10],
            [1, 1, 1, 1],
            [F(13, 5), F(9, 7), F(1, 5)],
        ]:
            self.assertEqual(two_batch(fees)[0], batch_brute(fees))

    def test_full_path_counts(self):
        plan = chain(100).plan()
        self.assertEqual((plan["median_queries"], plan["two_batch_queries"]), (7, 18))

    def test_cli(self):
        cmd = [
            sys.executable,
            "-B",
            "-m",
            "drilllocate",
            str(DATA / "chain.csv"),
            "--start",
            "0",
            "--count",
            "7",
            "--length",
            "5",
            "--threshold",
            "30",
            "--cap",
            "100",
        ]
        result = json.loads(subprocess.check_output(cmd, cwd=ROOT))
        self.assertEqual(result["decision"]["cuts"], {"S4": [17.5, 20, 22.5]})


@unittest.skipUnless(importlib.util.find_spec("scipy"), "optional SciPy dependency")
class Uncertainty(unittest.TestCase):
    def test_joint_loss(self):
        for d, e, v in [(0, 0, 31), (1, 0, 30.69), (0, 1, 30), (1, 1, 29.69)]:
            t = make([("A", 0, 10, 31)], delta_pct=d)
            self.assertAlmostEqual(joint_value(t, e), v)

    def test_unread_readings(self):
        t = make([("A", 0, 10, 31)])
        self.assertAlmostEqual(joint_value(t, 0, []), 0)
        with self.assertRaises(ValueError):
            joint_value(t, -1)

    def test_seeded_cut_oracle(self):
        self.assertLess(validate(25)["max_abs_lp_difference"], 1e-7)


if __name__ == "__main__":
    unittest.main()

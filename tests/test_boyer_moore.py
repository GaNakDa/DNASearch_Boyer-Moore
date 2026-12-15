"""Verification suite for Boyer-Moore implementation and archived benchmark parity.

Runs:
1. All 18,146 exhaustive, randomized, and repetitive correctness tests from benchmark.py.
2. Exact search-comparison count assertions for repetitive edge cases.
3. Preprocessing table & shift-rule invariants (bad-character, strong good-suffix, overlap shift[0]).
4. Deterministic 111-condition parity check between individual and team archived CSVs.
"""

from __future__ import annotations

import csv
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import benchmark
from boyer_moore import _preprocess, search_text, search_text_counted


class TestBoyerMoore(unittest.TestCase):
    def test_full_18146_benchmark_suite(self) -> None:
        passed = benchmark.tests()
        self.assertEqual(passed, 18146)

    def test_overlap_and_boundary_cases(self) -> None:
        self.assertEqual(search_text("AAAAA", "AAA"), [0, 1, 2])
        self.assertEqual(search_text("ACACACGT", "ACAC"), [0, 2])
        self.assertEqual(search_text("ACGAACGT", "ACGT"), [4])
        self.assertEqual(search_text("ACGT", "ACGTACGT"), [])
        self.assertEqual(search_text("AC", ""), [0, 1, 2])

    def test_shift_table_periodicity_invariants(self) -> None:
        # Smallest period p of periodic patterns must equal shift[0]
        for unit, expected_period in [("A", 1), ("AC", 2), ("ACGT", 4)]:
            pat = (unit * 32)[:32]
            _, shift, _ = _preprocess(pat)
            self.assertEqual(shift[0], expected_period)

    def test_repetitive_alignment_and_comparison_formulas(self) -> None:
        n, m = 1000, 32
        text_a = "A" * n

        # End mismatch: 1 comparison per alignment, shift = 1
        end_res = search_text_counted(text_a, "A" * (m - 1) + "T")
        self.assertEqual(len(end_res.positions), 0)
        self.assertEqual(end_res.alignments, n - m + 1)
        self.assertEqual(end_res.search_comparisons, n - m + 1)

        # Start mismatch: m comparisons per alignment, shift = m
        start_res = search_text_counted(text_a, "T" + "A" * (m - 1))
        self.assertEqual(len(start_res.positions), 0)
        expected_alignments = ((n - m) // m) + 1
        self.assertEqual(start_res.alignments, expected_alignments)
        self.assertEqual(start_res.search_comparisons, expected_alignments * m)

        # Full matches without Galil rule: m comparisons per alignment, shift = 1
        full_res = search_text_counted(text_a, "A" * m)
        self.assertEqual(len(full_res.positions), n - m + 1)
        self.assertEqual(full_res.alignments, n - m + 1)
        self.assertEqual(full_res.search_comparisons, (n - m + 1) * m)

    def test_archived_csv_deterministic_parity(self) -> None:
        team_csv = ROOT / "results" / "team_20261104" / "summary.csv"
        indiv_csv = ROOT / "results" / "individual_20261103" / "boyer_moore_results.csv"
        if not (team_csv.exists() and indiv_csv.exists()):
            self.skipTest("Archived CSVs not present")

        with team_csv.open(encoding="utf-8-sig") as f:
            team_bm = {
                (r["experiment"], r["text_file"], r["pattern_file"]): r
                for r in csv.DictReader(f)
                if r["algorithm"] == "Boyer-Moore"
            }
        with indiv_csv.open(encoding="utf-8-sig") as f:
            indiv_bm = {
                (r["experiment"], r["text_file"], r["pattern_file"]): r
                for r in csv.DictReader(f)
            }

        self.assertEqual(len(team_bm), 111)
        self.assertEqual(len(indiv_bm), 111)
        for key, tr in team_bm.items():
            ir = indiv_bm[key]
            for col in (
                "match_count",
                "preprocessing_comparisons",
                "search_comparisons",
                "total_comparisons",
                "positions_sha256",
            ):
                self.assertEqual(tr[col], ir[col], f"Mismatch on {key} {col}")


if __name__ == "__main__":
    unittest.main(verbosity=2)

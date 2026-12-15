"""Runnable demonstration of Boyer-Moore DNA pattern search.

Highlights:
1. Basic right-to-left matching and skipping on the presentation example.
2. Overlapping exact matches via full-match shift[0].
3. Alignment-count vs. comparison-count divergence on repetitive DNA.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from boyer_moore import _preprocess, search_text, search_text_counted


def trace_search(text: str, pattern: str) -> None:
    """Print each Boyer-Moore alignment and the chosen shift rule."""
    last, shift, prep_cmp = _preprocess(pattern, counted=True)
    n, m = len(text), len(pattern)
    print(f"Text:    {text} (n={n})")
    print(f"Pattern: {pattern} (m={m})")
    print(f"Bad-character last table: {last}")
    print(f"Good-suffix shift table:  {shift} (preprocessing comparisons={prep_cmp})")
    print("-" * 72)

    s = 0
    step = 0
    matches: list[int] = []
    while s <= n - m:
        step += 1
        j = m - 1
        cmp_here = 0
        while j >= 0:
            cmp_here += 1
            if pattern[j] != text[s + j]:
                break
            j -= 1

        if j < 0:
            matches.append(s)
            dist = shift[0]
            rule = f"FULL MATCH -> shift[0] = {dist}"
        else:
            gs = shift[j + 1]
            bc = j - last.get(text[s + j], -1)
            dist = max(gs, bc)
            winner = "good-suffix" if gs >= bc else "bad-character"
            rule = (
                f"mismatch at j={j} (P[{j}]={pattern[j]} != T[{s+j}]={text[s+j]}) -> "
                f"max(gs={gs}, bc={bc}) = {dist} [{winner}]"
            )
        print(f"Step {step:2d} | s={s:2d} | cmp={cmp_here:2d} | {rule}")
        s += dist

    print("-" * 72)
    print(f"Matches: {matches}\n")


def main() -> None:
    print("=== 1. Presentation Example (ACGT in ACGAACGT) ===")
    trace_search("ACGAACGT", "ACGT")

    print("=== 2. Overlapping Exact Matches (ACAC in ACACACGT) ===")
    trace_search("ACACACGT", "ACAC")

    print("=== 3. Repetitive DNA: Comparison Count vs. Alignment Overhead ===")
    text_a = "A" * 1000
    cases = [
        ("End mismatch (A*31 + T)", "A" * 31 + "T"),
        ("Start mismatch (T + A*31)", "T" + "A" * 31),
        ("Repeated full matches (A*32)", "A" * 32),
    ]
    print(f"Text: 'A' * {len(text_a)}, pattern length m = 32")
    print(f"{'Condition':<30} {'Matches':>8} {'Alignments':>11} {'Search Cmp':>11} {'Mean Shift':>11}")
    print("-" * 76)
    for label, pat in cases:
        res = search_text_counted(text_a, pat)
        mean_shift = res.total_shift / res.alignments if res.alignments else 0.0
        assert res.positions == search_text(text_a, pat)
        print(
            f"{label:<30} {len(res.positions):>8d} {res.alignments:>11d} "
            f"{res.search_comparisons:>11d} {mean_shift:>11.2f}"
        )


if __name__ == "__main__":
    main()

# Boyer–Moore DNA Pattern Search

**[Presentation video](https://drive.google.com/file/d/1c0qqhO_-0Qnu68kz-zjAbLAVQG3z4FV9/view?usp=sharing)** · **[Team report](TEAM_REPORT.md)** · [Source code (`boyer_moore.py`)](boyer_moore.py) · [Tests](tests/test_boyer_moore.py)

**Seokjin Lee (이석진) · Algorithms Group Project D1**  
Boyer–Moore implementation, shift and overlap testing, and runtime analysis  
Team repositories: [Boseok Kim (Naive & shared benchmark)](https://github.com/Boseok329/Algorithms_2026_2_DNA-Pattern-Search) · [Seonha Baek (KMP)](https://github.com/sw0311100-a11y/kmp-algorithm)

This repository documents the Python Boyer–Moore implementation I wrote for Team D1's DNA pattern search comparison. The goal is to find every exact, overlapping occurrence of a DNA pattern across random sequences, the *E. coli* K-12 genome, and synthetic repetitive sequences, then examine where Boyer–Moore wins, where it loses, and why.

On random and *E. coli* DNA, Boyer–Moore was the fastest of our three algorithms once pattern length reached 8 bases or more: at 4 million bases ($m = 32$) it averaged 69.6–75.8 ms (roughly 2.5×–2.7× faster than Naive), and at $m = 1{,}000$ on 1 million random bases it averaged 9.323 ms (5.06× faster than Naive) while checking only 0.104 characters per text base. On highly repetitive DNA with overlapping full matches, however, omitting the Galil rule caused it to re-check the full pattern at every shift and fall 16.6× behind KMP.

---

## 1. Problem definition

Given a DNA text $T$ of length $n$ and a pattern $P$ of length $m$ over the alphabet `A, C, G, T`, return every zero-based start index $s \in [0, n - m]$ where `T[s:s+m] == P`. Overlapping matches must all be included.

```text
Index        0 1 2 3 4 5 6 7
DNA Text     A C A C A C G T
Match s=0    A C A C          -> record 0
Match s=2        A C A C      -> record 2 (overlaps with s=0)

Pattern: ACAC
Result:  [0, 2]
```

Everything in this project covers exact substring search on linear strings. Approximate alignment with mismatches or indels, reverse-complement matching, and circular genome wrap-around are outside the scope. The biological dataset comes from *Escherichia coli* str. K-12 substr. MG1655, NCBI RefSeq `NC_000913.3` [4].

---

## 2. How the Boyer–Moore implementation works

Naive search and KMP both compare characters left to right. Boyer–Moore [1] compares from right to left instead, starting at `j = m - 1` and moving down toward `0`. Comparing from the right lets the algorithm skip entire alignments whenever a mismatch tells us the pattern cannot line up for several positions ahead.

My implementation in [`boyer_moore.py`](boyer_moore.py) uses both classical heuristics, the bad-character rule and the strong good-suffix rule, and intentionally leaves out the Galil rule [2].

### Bad-character and strong good-suffix shifts

When alignment `s` mismatches at pattern index `j` (`P[j] != T[s + j]`), two independent lower bounds tell us how far right we can safely move `s`:

1. The **bad-character rule** looks up the rightmost index of the mismatched text character `c = T[s + j]` inside `P` (stored in a dictionary `last`, defaulting to `-1` if `c` does not appear in `P`) and proposes shifting by `j - last.get(c, -1)`. Because this value can be zero or negative if `c` appears to the right of `j`, it cannot be used alone without a floor.
2. The **strong good-suffix rule** uses the suffix `P[j+1..m-1]` that just matched. It looks for the next rightmost copy of that suffix in `P` that is preceded by a different character than `P[j]`, or falls back to the widest border (a prefix of `P` matching a suffix of the matched region). This distance is precomputed in `shift[j + 1]` and is always at least `1`.

Taking the maximum of the two values gives a safe shift that never misses a valid occurrence:

$$s \leftarrow s + \max\big(\text{shift}[j + 1],\; j - \text{last.get}(T[s + j], -1)\big)$$

When a full match occurs (`j < 0`), we append `s` to the output list and advance by `shift[0]`. By construction, `shift[0]` equals the smallest period of `P`, so overlapping matches are preserved without sliding back to `s + 1` unnecessarily.

### Preprocessing and search code

The preprocessing function in [`boyer_moore.py`](boyer_moore.py#L12-L31) builds `last` and `shift` in two passes over `P`:

```python
def _preprocess(p, counted=False):
    m = len(p)
    last = {c: i for i, c in enumerate(p)}
    shift, border = [0]*(m+1), [0]*(m+1)
    i, j, count = m, m+1, 0
    border[i] = j
    while i > 0:
        while j <= m:
            if counted: count += 1
            if p[i-1] == p[j-1]: break
            if shift[j] == 0: shift[j] = j-i
            j = border[j]
        i -= 1
        j -= 1
        border[i] = j
    j = border[0]
    for i in range(m+1):
        if shift[i] == 0: shift[i] = j
        if i == j: j = border[j]
    return last, shift, count
```

Pass 1 walks backward from the end of the pattern, filling `border[i]` (the start index of the widest border of `P[i..m-1]`) and setting `shift[j] = j - i` whenever a border fails to extend because `p[i-1] != p[j-1]`. Pass 2 fills any remaining zeros in `shift` using the prefix-matching borders starting from `border[0]`.

The untimed search path in [`search_text`](boyer_moore.py#L33-L47) keeps the inner loop minimal so comparison-counting code never pollutes timing runs:

```python
def search_text(text: str, pattern: str) -> list[int]:
    """All overlapping positions (zero-based); preprocessing included."""
    n, m = len(text), len(pattern)
    if m == 0: return list(range(n+1))
    last, shift, _ = _preprocess(pattern)
    result, s = [], 0
    while s <= n-m:
        j = m-1
        while j >= 0 and pattern[j] == text[s+j]: j -= 1
        if j < 0:
            result.append(s)
            s += shift[0]
        else:
            s += max(shift[j+1], j-last.get(text[s+j], -1))
    return result
```

### Control flow

```mermaid
flowchart TD
    A["Input: text T (len n), pattern P (len m)"] --> B{"m == 0?"}
    B -- Yes --> C["Return [0, 1, ..., n]"]
    B -- No --> D["Build last dict and shift table in O(m)"]
    D --> E["Set s = 0, result = []"]
    E --> F{"s <= n - m?"}
    F -- No --> G["Return result"]
    F -- Yes --> H["Set j = m - 1"]
    H --> I{"j >= 0 and P[j] == T[s + j]?"}
    I -- Yes --> J["j -= 1"]
    J --> I
    I -- No --> K{"j < 0?"}
    K -- Yes --> L["Append s; s += shift[0]"]
    K -- No --> M["s += max(shift[j + 1], j - last.get(T[s + j], -1))"]
    L --> F
    M --> F
```

### Walkthrough on two small inputs

First, the presentation example `P = ACGT` in `T = ACGAACGT`. Preprocessing produces `last = {'A': 0, 'C': 1, 'G': 2, 'T': 3}` and `shift = [4, 4, 4, 4, 1]`.

| Step | Alignment `s` | Text window | Checks (right to left) | Result | Shift taken |
|---:|---:|---|---|---|---|
| 1 | 0 | `ACGA` | `P[3]=T != T[3]=A` | Mismatch at `j=3` | `max(gs=1, bc=3-0=3) = 3` |
| 2 | 3 | `AACG` | `P[3]=T != T[6]=G` | Mismatch at `j=3` | `max(gs=1, bc=3-2=1) = 1` |
| 3 | 4 | `ACGT` | `T=T, G=G, C=C, A=A` | Full match at 4 | `shift[0] = 4` (done) |

Boyer–Moore skips alignments `1` and `2` completely and finishes in 6 character comparisons, compared to 12 for Naive search on the same input.

Second, an overlapping example: `P = ACAC` in `T = ACACACGT`. Here `last = {'A': 2, 'C': 3}` and `shift = [2, 2, 2, 4, 1]`.

| Step | Alignment `s` | Text window | Checks (right to left) | Result | Shift taken |
|---:|---:|---|---|---|---|
| 1 | 0 | `ACAC` | `C=C, A=A, C=C, A=A` | Match at 0 | `shift[0] = 2` |
| 2 | 2 | `ACAC` | `C=C, A=A, C=C, A=A` | Match at 2 | `shift[0] = 2` |
| 3 | 4 | `ACGT` | `P[3]=C != T[7]=T` | Mismatch at `j=3` | `max(gs=1, bc=3-(-1)=4) = 4` (done) |

Because `ACAC` has smallest period 2, `shift[0]` moves `s` from 0 directly to 2 and catches the overlapping match. At step 2, however, the loop resets `j = m - 1` and re-compares the `AC` prefix that step 1 already verified. On short texts that extra check does not matter, but on long repetitive inputs it becomes the main bottleneck.

### Complexity and public interface

For a text of length $n$, pattern of length $m > 0$, and $z$ matches:

- Preprocessing takes $O(m)$ time and $O(m)$ space (`last`, `shift`, and `border`).
- Search time is sublinear on typical DNA inputs because the average shift $\bar{\Delta}$ is larger than 1, but the conservative worst-case bound for this implementation is $O(nm)$. Searching `A`*32 in `A`*70,000 actually performs $(n - m + 1) \cdot m$ comparisons, so claiming $O(n)$ worst-case time would be wrong without the Galil rule.
- Auxiliary space is $O(m + z)$, excluding the input strings themselves.

The module exposes `search_text(text, pattern)` for timed runs, `search_text_counted(text, pattern)` returning a `SearchResult(positions, preprocessing_comparisons, search_comparisons, alignments, total_shift)` dataclass for telemetry, and file-based wrappers `boyer_moore(pattern, txt_file)` and `boyer_moore_counted(pattern, txt_file)` (also callable from the CLI).

---

## 3. Correctness tests and benchmark setup

Before measuring runtime, [`benchmark.py`](benchmark.py#L16-L42) verifies both `search_text` and `search_text_counted` against an independent reference built on repeated `str.find(p, prev + 1)` calls across 18,146 test pairs:

- All 16,065 combinations of binary `A/C` texts (lengths 0–7) and patterns (lengths 0–5), which catch subtle border and shift boundary bugs.
- 2,000 random `ACGT` pairs generated with fixed seed `20261103` (text length 0–200, pattern length 0–80).
- 81 periodic boundary cases over `A`, `AC`, and `ACGT` repeats for lengths 1 through 201 (full match, start mismatch, and end mismatch).
- 3 exact comparison-count assertions on `'A'*100` (`2,208`, `69`, and `96` search comparisons) to confirm the shift rules do not silently over- or under-compare.

We have two sets of archived CSV measurements from the same 111 input conditions (see [`TEAM_REPORT.md`](TEAM_REPORT.md) for the full experiment design):

| Dataset | Environment | What it is used for here |
|:--|:--|:--|
| Team benchmark ([`results/team_20261104/summary.csv`](results/team_20261104/summary.csv)) [6] | Intel Core Ultra 7 265F, Windows 11, Python 3.14.6 | All cross-algorithm runtimes (Naive vs. KMP vs. Boyer–Moore) and `tracemalloc` peak memory [3] |
| Individual Boyer–Moore run ([`results/individual_20261103/boyer_moore_results.csv`](results/individual_20261103/boyer_moore_results.csv)) | AMD64, Windows 11, Python 3.12.14 | Deterministic alignment counts (`alignments`) and mean shift distances (`mean_shift`), plus independent confirmation of timing trends |

Every timed measurement runs 1 warm-up followed by 5 timed runs using `time.perf_counter_ns()`. Timing covers preprocessing, search, and building the output position list; file I/O, comparison counters, validation, and memory tracing are kept out of timed calls. Across all 111 conditions, every deterministic column (`match_count`, `preprocessing_comparisons`, `search_comparisons`, `total_comparisons`, and `positions_sha256`) matches identically between the November 3 individual CSV and the November 4 team CSV (verified automatically in [`tests/test_boyer_moore.py`](tests/test_boyer_moore.py)).

---

## 4. Results

### Experiment 1: scaling with DNA length

Experiment 1 fixes pattern length at $m = 32$ and increases DNA length from 100,000 to 4,000,000 bases across random DNA and *E. coli* DNA (three patterns per length and source).

![Experiment 1: Boyer-Moore DNA length scaling and shift efficiency](figures/boyer_moore/bm_exp1_dna_scaling.svg)
*Figure 1. Left: mean runtime from the team benchmark (November 4) comparing Boyer–Moore against Naive as DNA length grows. Right: mean shift per alignment from the deterministic telemetry. Generated from the archived CSVs using [`scripts/plot_boyer_moore_figures.py`](scripts/plot_boyer_moore_figures.py).*

| Source | DNA length `n` | Naive (ms) | KMP (ms) | Boyer–Moore (ms) | Speedup vs. Naive | BM search cmp | BM alignments | Mean shift |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| Random | 100,000 | 5.023 | 4.491 | **1.979** | 2.54× | 22,225 | 15,745 | 6.57 |
| Random | 500,000 | 23.777 | 20.720 | **9.302** | 2.56× | 111,708 | 79,261 | 6.53 |
| Random | 1,000,000 | 47.703 | 42.728 | **19.193** | 2.49× | 223,732 | 158,782 | 6.52 |
| Random | 2,000,000 | 101.138 | 89.620 | **38.602** | 2.62× | 447,384 | 317,603 | 6.52 |
| Random | 4,000,000 | 189.649 | 169.181 | **75.848** | 2.50× | 893,944 | 634,308 | 6.53 |
| *E. coli* | 100,000 | 4.751 | 4.206 | **1.691** | 2.81× | 20,393 | 14,366 | 7.33 |
| *E. coli* | 1,000,000 | 46.676 | 41.572 | **17.106** | 2.73× | 204,299 | 144,934 | 7.28 |
| *E. coli* | 4,000,000 | 187.181 | 168.939 | **69.597** | 2.69× | 817,882 | 576,783 | 7.30 |

Runtime scales almost linearly with $n$ for all three algorithms, but Boyer–Moore rises at less than half the slope. Once $n \ge 100{,}000$, the 35–44 comparisons spent preprocessing a 32-base pattern are negligible. Because the base distribution stays steady across longer prefixes, the average shift stays constant at ~6.53 bases on random DNA and ~7.30 bases on *E. coli*. That keeps search comparisons near 0.20–0.22 per text base (roughly 6× fewer than Naive's 1.33 per base). The independent November 3 run on AMD64/Python 3.12 showed the same linear scaling (`2.383 → 96.631 ms` on random DNA and `2.195 → 87.856 ms` on *E. coli*). The full three-algorithm team plot is in [`figures/team/experiment1_time.png`](figures/team/experiment1_time.png).

---

### Experiment 2: pattern length and alphabet effects

Experiment 2 holds DNA length fixed at 1,000,000 bases and varies pattern length across nine values from 4 to 1,000 bases.

![Experiment 2: Sublinear shift and comparisons per base](figures/boyer_moore/bm_exp2_sublinear_shift.svg)
*Figure 2. Left: average shift distance per alignment as pattern length increases. Right: search-stage character comparisons divided by text length ($n = 1{,}000{,}000$). Both datasets remain well below 1.0 comparison per text character.*

![Team comparison: Runtime by pattern length](figures/team/experiment2_time.png)
*Figure 3. Team three-algorithm runtime comparison by pattern length ($n = 1{,}000{,}000$) from the November 4 benchmark [6].*

| Source | Pattern `m` | Naive (ms) | KMP (ms) | Boyer–Moore (ms) | BM search cmp | Cmp / base | Prep cmp | Alignments | Mean shift |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| Random | 4 | 47.816 | 42.326 | **40.163** | 477,158 | 0.477 | 3.0 | 342,202 | 2.93 |
| Random | 16 | 47.224 | 43.243 | **27.192** | 313,225 | 0.313 | 18.7 | 227,144 | 4.57 |
| Random | 32 | 47.161 | 42.107 | **19.268** | 223,732 | 0.224 | 37.7 | 158,782 | 6.52 |
| Random | 128 | 46.594 | 41.584 | **16.538** | 193,106 | 0.193 | 154.3 | 137,423 | 7.40 |
| Random | 256 | 47.021 | 41.528 | **14.435** | 171,784 | 0.172 | 319.7 | 123,408 | 8.16 |
| Random | 512 | 50.363 | 44.656 | **12.396** | 129,497 | 0.129 | 637.7 | 94,219 | 12.09 |
| Random | 1,000 | 47.181 | 41.736 | **9.323** | 103,734 | 0.104 | 1,247.3 | 73,948 | 13.52 |
| *E. coli* | 4 | 47.984 | **41.879** | 43.013 | 520,894 | 0.521 | 3.3 | 364,057 | 2.76 |
| *E. coli* | 32 | 47.063 | 41.698 | **17.519** | 204,299 | 0.204 | 39.7 | 144,934 | 7.28 |
| *E. coli* | 64 | 47.607 | 42.263 | **18.654** | 219,293 | 0.219 | 80.3 | 153,124 | 7.09 |
| *E. coli* | 256 | 46.663 | 42.258 | **11.874** | 141,233 | 0.141 | 314.3 | 103,518 | 10.10 |
| *E. coli* | 512 | 46.341 | 42.078 | **14.376** | 160,633 | 0.161 | 641.0 | 112,652 | 8.88 |
| *E. coli* | 1,000 | 47.862 | 42.605 | **12.792** | 140,805 | 0.141 | 1,255.3 | 99,537 | 10.04 |

While Naive (~47 ms) and KMP (~42 ms) barely respond to pattern length, Boyer–Moore drops from 40.163 ms down to 9.323 ms on random DNA (a 4.31× drop, and 5.06× faster than Naive at $m = 1{,}000$). Two subtleties in Table 2 stand out when looking closely at the numbers.

First, increasing $m$ by 250× only increased the average shift from 2.93 to 13.52 bases, and on *E. coli* the curve is not strictly monotonic: $m = 64$ (18.654 ms, mean shift 7.09) ran slower than $m = 32$ (17.519 ms, mean shift 7.28), and $m = 512$ (14.376 ms, mean shift 8.88) ran slower than $m = 256$ (11.874 ms, mean shift 10.10). That behavior comes from DNA's four-letter alphabet. In random or genomic DNA, all four bases `A, C, G, T` usually appear within the final 10–15 positions of a pattern, which caps the bad-character shift on a mismatch at `j = m - 1` regardless of how long the pattern is. When one of the three sampled patterns happens to pack all four bases near its right end, average shift shrinks and runtime bumps back up.

Second, at $m = 4$ on *E. coli*, KMP finished slightly ahead of Boyer–Moore (41.879 ms vs. 43.013 ms) even though Boyer–Moore made less than half as many search comparisons (520,894 vs. ~1.25 million). With an average shift of only 2.76 bases, Boyer–Moore executes 364,057 outer-loop iterations, and each iteration pays a Python dictionary lookup (`last.get`), a `max(...)` call, and index math. When shifts are very small, that per-alignment overhead cancels out the saved character comparisons.

---

### Experiment 3: repetitive DNA, alignment cost, and the missing Galil rule

Experiment 3 tests synthetic texts of `A`, `AC`, and `ACGT` repeats (up to 70,000 bases, $m = 32$) under three pattern types: mismatch at the last character, mismatch at the first character, and repeated full matches.

![Experiment 3: Repetitive DNA period scaling and alignment overhead](figures/boyer_moore/bm_exp3_repetitive_periods.svg)
*Figure 4. Left: repeated full-match runtimes across periods $p \in \{1, 2, 4\}$ (`A`, `AC`, `ACGT`), comparing Boyer–Moore without the Galil rule against KMP. Right: end mismatch vs. start mismatch on 70,000 repeated `A` bases. Both make ~70,000 comparisons, yet end mismatch takes 3.24× longer.*

| Repeat unit (`p = shift[0]`) | Condition | Matches | Naive (ms) | KMP (ms) | Boyer–Moore (ms) | BM search cmp | Alignments | Mean shift |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|
| `A` (`p = 1`) | End mismatch (`A`*31 + mismatch) | 0 | 60.800 | **4.619** | 6.431 | 69,969 | 69,969 | 1.00 |
| `A` (`p = 1`) | Start mismatch (mismatch + `A`*31) | 0 | 2.325 | **1.944** | 1.985 | 69,984 | 2,187 | 32.00 |
| `A` (`p = 1`) | Repeated full matches (`A`*32) | 69,969 | 62.740 | **3.735** | 62.030 | 2,239,008 | 69,969 | 1.00 |
| `AC` (`p = 2`) | End mismatch | 0 | 33.624 | 3.589 | **3.338** | 34,985 | 34,985 | 2.00 |
| `AC` (`p = 2`) | Start mismatch | 0 | 2.255 | 2.023 | **1.960** | 69,984 | 2,187 | 32.00 |
| `AC` (`p = 2`) | Repeated full matches | 34,985 | 32.392 | **2.979** | 31.068 | 1,119,520 | 34,985 | 2.00 |
| `ACGT` (`p = 4`) | End mismatch | 0 | 16.902 | 2.985 | **1.674** | 17,493 | 17,493 | 4.00 |
| `ACGT` (`p = 4`) | Start mismatch | 0 | 2.987 | 2.807 | **2.135** | 69,984 | 2,187 | 32.00 |
| `ACGT` (`p = 4`) | Repeated full matches | 17,493 | 17.419 | **3.085** | 14.921 | 559,776 | 17,493 | 4.00 |

Looking at the first two rows (`A` repeats, no matches) reveals something easy to miss if you only track character comparisons. On `end_mismatch`, Boyer–Moore mismatches immediately at `j = 31` (1 comparison) and shifts by 1, giving 69,969 alignments and 69,969 comparisons. On `start_mismatch`, it matches 31 `A`s before failing at `j = 0` (32 comparisons) and jumps by 32 via the good-suffix table, giving 2,187 alignments and 69,984 comparisons. Even though `end_mismatch` performed 15 fewer character comparisons, it took **6.431 ms** instead of **1.985 ms** (3.24× slower on the team PC, and 9.279 ms vs. 2.478 ms on my own PC). The extra time comes entirely from running the outer shift loop, `last.get(...)`, and `max(...)` 32 times more often, while `start_mismatch` spends almost all its work inside the tighter inner comparison loop. (Naive shows the opposite pattern: left-to-right scanning makes `end_mismatch` do 2,239,008 comparisons and take 60.800 ms.)

On repeated full matches, the missing Galil rule shows up directly in the comparison counts. After each match, `boyer_moore.py` shifts by the pattern's smallest period `p = shift[0]` and resets `j = m - 1`, re-checking the `m - p` overlapping characters that were just confirmed. For $n = 70{,}000$ and $m = 32$, the search comparisons match the exact formula:

$$\text{Search comparisons} = m \cdot \left(\left\lfloor \frac{n - m}{p} \right\rfloor + 1\right)$$

- `A` ($p = 1$): $32 \times 69{,}969 = 2{,}239{,}008$ comparisons, 62.030 ms (16.61× slower than KMP's 3.735 ms)
- `AC` ($p = 2$): $32 \times 34{,}985 = 1{,}119{,}520$ comparisons (half), 31.068 ms (10.43× slower than KMP)
- `ACGT` ($p = 4$): $32 \times 17{,}493 = 559{,}776$ comparisons (one quarter), 14.921 ms (4.84× slower than KMP)

Adding Galil's rule [2] (remembering that the leftmost `m - p` characters already match after a full match so the next scan stops early) would bring those comparison counts down to $O(n)$, matching KMP's 70,000 comparisons. See [`figures/team/experiment3_time.png`](figures/team/experiment3_time.png) for the team's A-only comparison chart.

---

### Memory usage and Python integer allocation

![Space-time trade-off: peak Python memory vs speedup](figures/boyer_moore/bm_memory_tradeoff.svg)
*Figure 5. Left: mean peak traced Python allocations (`tracemalloc`, KiB) on 1,000,000-base random DNA for $m = 8 \dots 1{,}000$ ($m = 4$ is omitted from the curve because ~3,887 output positions push all three algorithms to ~154 KiB). Right: runtime speedup over Naive across all nine pattern lengths.*

| Pattern `m` (Random DNA, `n = 1M`) | Avg matches | Naive peak (KiB) | KMP peak (KiB) | Boyer–Moore peak (KiB) | BM / KMP ratio | BM speedup vs. Naive |
|--:|--:|--:|--:|--:|--:|--:|
| 4 | 3,887 | 153.84 | 153.88 | 154.33 | 1.00× | 1.19× |
| 32 | 1 | 0.26 | 0.52 | 1.10 | 2.12× | 2.45× |
| 256 | 1 | 0.26 | 2.27 | 4.70 | 2.07× | 3.26× |
| 512 | 1 | 0.29 | 4.33 | 24.88 | 5.75× | 4.06× |
| 1,000 | 1 | 0.29 | 8.14 | 47.80 | 5.87× | 5.06× |

Boyer–Moore allocates both `shift` and `border` (each of length `m + 1`) plus the `last` dictionary, while KMP only allocates one `lps` list of length `m`. That explains the ~2× ratio up to `m = 256`.

Between `m = 256` and `m = 512`, however, Boyer–Moore's traced allocation jumps from 4.70 KiB to 24.88 KiB, then to 47.80 KiB at `m = 1,000` (5.87× KMP). That sudden jump is a CPython artifact: CPython pre-allocates immortal integer objects for `[-5, 256]`. When `m <= 256`, every entry placed in `shift` and `border` reuses those cached integers, so `tracemalloc` only sees the list pointer arrays. Once `m > 256`, values above 256 inside `border` and `shift` require freshly allocated 28-byte Python `int` objects. (KMP's `lps` values on random DNA stay small, usually 0, 1, or 2, so KMP stays inside the small-int cache even at `m = 1,000`.) For `m = 4`, output positions dominate everything (~154 KiB on random DNA and ~184 KiB on *E. coli*) across all three implementations. Team comparison plots for comparisons and memory are in [`figures/team/experiment2_comparisons.png`](figures/team/experiment2_comparisons.png) and [`figures/team/experiment2_memory.png`](figures/team/experiment2_memory.png).

---

## 5. Trade-offs and when to use something else

| Situation | Better choice from these tests | Reasoning |
|:--|:--|:--|
| Random or genomic DNA with medium/long patterns (`m >= 8`) | Boyer–Moore | Skipping alignments cut comparisons by up to 12.9× and runtime by 2.5×–5.1× over Naive, while keeping auxiliary memory under 48 KiB. |
| Highly repetitive DNA with dense overlapping full matches | KMP (or Boyer–Moore with Galil rule) | Without the Galil rule, Boyer–Moore degrades to $O(nm)$ (`62.030 ms` vs. KMP's `3.735 ms` on `A`*70,000). |
| Very short patterns (`m <= 4`) in Python | KMP or benchmark on target data | Small shifts (`2.76` bases on *E. coli*) do not pay back Boyer–Moore's per-shift dictionary and loop overhead. |
| Reference oracle or minimal-code baseline | Naive | No preprocessing structures (`< 0.3 KiB` overhead when matches are sparse), easy to audit for correctness. |

A few limitations apply to these conclusions. All measurements come from Python on Windows; in C or Rust, where dictionary lookup becomes a direct 4-element or 256-element byte table lookup, the crossover point at `m = 4` and the alignment-overhead ratio on `end_mismatch` would shrink. Implementing the Galil rule in `boyer_moore.py` would also fix the repetitive full-match bottleneck without losing sublinear speed on random DNA. Finally, real bioinformatics pipelines that align millions of reads with sequencing errors rely on indexed structures (FM-index / BWT) and approximate alignment rather than single-pattern exact search.

---

## 6. My role in Team D1

My responsibilities on the project were:

- Writing [`boyer_moore.py`](boyer_moore.py) with both the untimed search path and the comparison/alignment/shift telemetry path, plus UTF-8 file search support.
- Building the 18,146-case correctness suite, exact comparison-count assertions, and SHA-256 input integrity checks in [`benchmark.py`](benchmark.py).
- Analyzing alignment counts and mean shift distances across all 111 conditions, specifically investigating the mismatch-position runtime gap, the *E. coli* pattern-length dips, and the period scaling of repetitive full matches.
- Preparing the Boyer–Moore explanation slides and trace examples and recording my section of the final presentation video ([watch here](https://drive.google.com/file/d/1c0qqhO_-0Qnu68kz-zjAbLAVQG3z4FV9/view?usp=sharing)).

---

## 7. Running the code locally

Everything runs on Python 3.10+ using only the standard library.

```text
.
├── README.md                            # Boyer-Moore report and analysis
├── TEAM_REPORT.md                       # Shared Team D1 comparison report
├── boyer_moore.py                       # Boyer-Moore implementation (BC + Strong GS, no Galil)
├── benchmark.py                         # 18,146 correctness tests + 111-condition benchmark
├── examples/boyer_moore_demo.py         # Step-by-step shift trace and repetitive-DNA demo
├── tests/test_boyer_moore.py            # Unit tests and individual/team CSV parity check
├── scripts/plot_boyer_moore_figures.py  # Pure-stdlib SVG figure generator
├── figures/                             # Boyer-Moore SVGs and team comparison PNGs
├── results/                             # Archived Nov 3 individual and Nov 4 team CSVs
└── data/                                # Frozen random, E. coli, and repetitive DNA inputs
```

From the repository root:

```bash
# Run the step-by-step trace and repetitive-DNA comparison demo
python -B -X utf8 examples/boyer_moore_demo.py

# Run all 18,146 correctness tests, periodicity checks, and 111-condition CSV parity checks
python -B -X utf8 tests/test_boyer_moore.py

# Search a DNA file directly from the command line
python -B -X utf8 boyer_moore.py "ACAC" data/text_repeat_AC_n10000.txt

# Regenerate the 4 Boyer-Moore SVG charts from the archived CSVs
python -B -X utf8 scripts/plot_boyer_moore_figures.py

# Re-run the 111-condition Boyer-Moore benchmark (overwrites results/boyer_moore_results.csv)
python -B -X utf8 benchmark.py --source data --repeats 5
```

---

## References

1. Boyer, R. S., & Moore, J. S. (1977). [A Fast String Searching Algorithm](https://doi.org/10.1145/359842.359859). *Communications of the ACM*, 20(10), 762–772.
2. Galil, Z. (1979). [On Improving the Worst Case Running Time of the Boyer–Moore String Matching Algorithm](https://doi.org/10.1145/359146.359148). *Communications of the ACM*, 22(9), 505–508.
3. Python Software Foundation. [`tracemalloc` — Trace memory allocations](https://docs.python.org/3.14/library/tracemalloc.html). *Python 3.14 Documentation*.
4. NCBI RefSeq. [*Escherichia coli* str. K-12 substr. MG1655, complete genome — NC_000913.3](https://www.ncbi.nlm.nih.gov/nuccore/NC_000913.3).
5. Knuth, D. E., Morris, J. H., Jr., & Pratt, V. R. (1977). [Fast Pattern Matching in Strings](https://doi.org/10.1137/0206024). *SIAM Journal on Computing*, 6(2), 323–350.
6. Algorithms Team D1 (2026). [Team Report: DNA Pattern Search](TEAM_REPORT.md), archived November 4, 2026 benchmark dataset ([`summary.csv`](results/team_20261104/summary.csv), [`runs.csv`](results/team_20261104/runs.csv), [`conditions.csv`](results/team_20261104/conditions.csv)).

**AI assistance:** AI coding assistants helped organize the repository layout, write the stdlib SVG plotting script, and edit the English text. All algorithm code, correctness tests, shift telemetry, and reported benchmark measurements come directly from the Team D1 implementation and archived CSVs.

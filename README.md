# Boyer–Moore DNA Pattern Search: Sublinear Skipping, Shift Mechanics, and Repetitive-Input Trade-offs

> **An engineering deep dive into full Boyer–Moore exact string matching (Bad-Character + Strong Good-Suffix, without the Galil rule) evaluated across 111 random, *E. coli*, and synthetic repetitive DNA conditions.**

**Author:** Seokjin Lee (이석진) · Algorithms Group Project D1 (Korea University, DCSS 309)  
**Role:** Boyer–Moore implementation, shift/overlap verification, alignment telemetry, and runtime analysis  
**Teammates:** Boseok Kim ([Naive & Team Repository](https://github.com/Boseok329/Algorithms_2026_2_DNA-Pattern-Search)) · Seonha Baek ([KMP Repository](https://github.com/sw0311100-a11y/kmp-algorithm))

**[Watch Presentation Video (Mandatory)](https://drive.google.com/file/d/1c0qqhO_-0Qnu68kz-zjAbLAVQG3z4FV9/view?usp=sharing)** · **[Read Full Team Report](https://github.com/Boseok329/Algorithms_2026_2_DNA-Pattern-Search/blob/main/TEAM_REPORT.md)** · **[Source Code (`boyer_moore.py`)](boyer_moore.py)** · **[Verification Suite (`tests/`)](tests/test_boyer_moore.py)**

---

## Executive Summary

When searching megabase-scale DNA strings over the four-letter alphabet $\Sigma = \{\texttt{A}, \texttt{C}, \texttt{G}, \texttt{T}\}$, scanning every alignment from left to right wastes work whenever a mismatch could have ruled out multiple upcoming positions at once. **Boyer–Moore** [1] reverses the comparison direction—matching from right to left—and combines the **bad-character** and **strong good-suffix** rules to skip alignments safely.

Across our team's **111-condition benchmark (1,665 timed runs)** [6]:

- **Fastest on random and genomic DNA:** At **4,000,000 bases** ($m = 32$), Boyer–Moore averaged **75.848 ms** (random DNA) and **69.597 ms** (*E. coli* K-12 MG1655 [4])—**2.50×–2.69× faster than Naive** and **2.23×–2.43× faster than KMP**.
- **True sublinear search as patterns grow:** On 1,000,000-base random DNA, increasing pattern length from $m = 4$ to $m = 1{,}000$ grew the mean alignment shift from **2.93 to 13.52 bases**, cut search-stage comparisons from **0.477 to 0.104 per DNA base**, and reduced runtime from **40.163 ms to 9.323 ms** (**5.06× faster than Naive**).
- **Two non-obvious trade-offs exposed by our experiments:**
  1. **Comparison count alone does not predict runtime.** On 70,000 repeated `A` bases, an end-character mismatch (`69,969` comparisons) was **3.24× slower** (`6.431 ms`) than a start-character mismatch (`69,984` comparisons, `1.985 ms`) because it executed **32× more outer-loop alignments and shift lookups**.
  2. **Omitting the Galil rule creates a quadratic vulnerability on periodic full matches.** On 70,000 repeated `A` bases with 69,969 overlapping matches, Boyer–Moore re-verified all 32 characters at every shift (`2,239,008` comparisons, `62.030 ms`), trailing KMP (`3.735 ms`, `70,000` comparisons) by **16.61×**.

---

## 1. Problem Definition

Given a linear DNA text $T$ of length $n$ and a pattern $P$ of length $m$ over $\Sigma = \{\texttt{A}, \texttt{C}, \texttt{G}, \texttt{T}\}$, return **every zero-based starting index** $s \in [0, n - m]$ such that:

$$T[s : s + m] = P$$

All **overlapping occurrences** must be preserved. For example, searching `P = ACAC` in `T = ACACACGT` must return `[0, 2]`, and searching `P = AAA` in `T = AAAAA` must return `[0, 1, 2]`.

```text
Index        0 1 2 3 4 5 6 7
DNA Text     A C A C A C G T
Match s=0    A C A C          -> full match, record 0
Match s=2        A C A C      -> overlapping match, record 2
Result:      [0, 2]
```

### Scope & Constraints

- **Exact substring matching only:** Substitutions, insertions, deletions (approximate alignment), reverse complements, and circular genome wrap-around are outside the scope of this study.
- **Genomic dataset:** *Escherichia coli* str. K-12 substr. MG1655 complete genome (**NCBI RefSeq `NC_000913.3`** [4]), normalized to uppercase `A/C/G/T` linear prefixes of lengths up to 4,000,000 bases.
- **Full-output contract:** Every algorithm must return the complete sorted list of all overlapping match positions, meaning output construction affects both runtime and peak Python memory when matches are dense.

---

## 2. Algorithm Design & Implementation

The evaluated implementation in [`boyer_moore.py`](boyer_moore.py) implements **full Boyer–Moore** combining both the **Bad-Character Rule** and the **Strong Good-Suffix Rule**, intentionally **without the Galil optimization** [2] so that its exact behavior on overlapping periodic matches can be measured directly.

### 2.1 Core Idea: Right-to-Left Comparison + Maximum Safe Shift

At alignment $s$, characters are compared from right to left ($j = m - 1$ down to $0$):

1. **Mismatch at index $j$ ($P[j] \neq T[s + j]$):**
   - **Bad-character shift:** Align the rightmost occurrence of mismatched character $c = T[s + j]$ in $P$ beneath $s + j$:
     $$\Delta_{\text{BC}}(j, c) = j - \text{last}[c]$$
     where $\text{last}[c] = -1$ if $c \notin P$. (Note: $\Delta_{\text{BC}}$ can be negative if $c$ appears to the right of $j$, so combining it with $\Delta_{\text{GS}} \ge 1$ guarantees forward progress.)
   - **Strong good-suffix shift:** Using the already-matched suffix $P[j+1 \dots m-1]$, shift to the next rightmost occurrence of that suffix preceded by a *different* character than $P[j]$, or—if none exists—to the longest prefix of $P$ matching a suffix of $P[j+1 \dots m-1]$:
     $$\Delta_{\text{GS}}(j) = \text{shift}[j + 1]$$
   - **Combined safe shift:** Take the larger of the two guaranteed-safe shifts:
     $$s \leftarrow s + \max\big(\text{shift}[j + 1],\; j - \text{last.get}(T[s + j], -1)\big)$$

2. **Full match ($j < 0$):**
   - Record position $s$ and advance by $\text{shift}[0]$, which equals $m - \text{border}[0]$ (the **smallest period** of $P$). This guarantees that no overlapping match is ever skipped.

### 2.2 Two-Pass Strong Good-Suffix Preprocessing

In [`_preprocess(p, counted=False)`](boyer_moore.py#L12-L31), both tables are constructed in $O(m)$ time:

```python
def _preprocess(p, counted=False):
    m = len(p)
    last = {c: i for i, c in enumerate(p)}
    shift, border = [0]*(m+1), [0]*(m+1)
    i, j, count = m, m+1, 0
    border[i] = j
    # Pass 1: Strong good-suffix shifts (matching suffix preceded by a different char)
    while i > 0:
        while j <= m:
            if counted: count += 1
            if p[i-1] == p[j-1]: break
            if shift[j] == 0: shift[j] = j-i
            j = border[j]
        i -= 1
        j -= 1
        border[i] = j
    # Pass 2: Fallback shifts using widest border (prefix matching a suffix)
    j = border[0]
    for i in range(m+1):
        if shift[i] == 0: shift[i] = j
        if i == j: j = border[j]
    return last, shift, count
```

And the uninstrumented search loop in [`search_text(text, pattern)`](boyer_moore.py#L33-L47):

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

### 2.3 Search Control Flow

```mermaid
flowchart TD
    A["Input: text T (len n), pattern P (len m)"] --> B{"m == 0?"}
    B -- Yes --> C["Return [0, 1, ..., n]"]
    B -- No --> D["Preprocess last dict and strong good-suffix shift table O(m)"]
    D --> E["Initialize s = 0, result = []"]
    E --> F{"s <= n - m?"}
    F -- No --> G["Return result"]
    F -- Yes --> H["Set j = m - 1"]
    H --> I{"j >= 0 and P[j] == T[s + j]?"}
    I -- Yes --> J["Decrement j = j - 1"]
    J --> I
    I -- No --> K{"j < 0? (Full Match)"}
    K -- Yes --> L["Append s to result; s += shift[0]"]
    K -- No --> M["s += max(shift[j + 1], j - last.get(T[s + j], -1))"]
    L --> F
    M --> F
```

### 2.4 Step-by-Step Traces

#### Trace A: Skipping Alignments (`P = ACGT` in `T = ACGAACGT`)

Preprocessed tables: `last = {'A': 0, 'C': 1, 'G': 2, 'T': 3}`, `shift = [4, 4, 4, 4, 1]`.

| Step | Alignment $s$ | Window $T[s:s+4]$ | Right-to-Left Checks | Outcome | Shift Calculation |
|---:|---:|---|---|---|
| 1 | `0` | `ACGA` | `P[3]=T != T[3]=A` | Mismatch at $j=3$ | `max(gs=1, bc=3-0=3) = 3` *(bad-character)* |
| 2 | `3` | `AACG` | `P[3]=T != T[6]=G` | Mismatch at $j=3$ | `max(gs=1, bc=3-2=1) = 1` *(tie)* |
| 3 | `4` | `ACGT` | `T=T, G=G, C=C, A=A` | **Full match at `4`** | `shift[0] = 4` → $s=8 > 4$, stop |

Total search comparisons: **6** (compared to 12 for Naive on the same string). Alignments `s=1` and `s=2` were skipped completely.

#### Trace B: Preserving Overlapping Matches (`P = ACAC` in `T = ACACACGT`)

Preprocessed tables: `last = {'A': 2, 'C': 3}`, `shift = [2, 2, 2, 4, 1]`.

| Step | Alignment $s$ | Window $T[s:s+4]$ | Right-to-Left Checks | Outcome | Shift Calculation |
|---:|---:|---|---|---|
| 1 | `0` | `ACAC` | `C=C, A=A, C=C, A=A` | **Match at `0`** | `shift[0] = 2` (smallest period of `ACAC`) |
| 2 | `2` | `ACAC` | `C=C, A=A, C=C, A=A` | **Match at `2`** | `shift[0] = 2` |
| 3 | `4` | `ACGT` | `P[3]=C != T[7]=T` | Mismatch at $j=3$ | `max(gs=1, bc=3-(-1)=4) = 4` → $s=8 > 4$, stop |

Output: `[0, 2]`. Notice that at Step 2, without the Galil rule, `P[0..1] = AC` was re-compared even though Step 1 had already verified it—the exact mechanism that scales into an $O(nm)$ bottleneck on long periodic texts (Section 4.3).

### 2.5 Complexity & Interface Summary

| Metric | Complexity | Notes |
|:--|:--|:--|
| Preprocessing time | $O(m)$ | Builds `last` dict ($|\Sigma| \le 4$ for DNA) and `border`/`shift` arrays of length $m + 1$. |
| Best / typical search time | Sublinear ($\approx O(n / \bar{\Delta})$) | Mean shift $\bar{\Delta}$ reached **13.52 bases** at $m = 1{,}000$ on random DNA (0.104 comparisons/base). |
| Worst-case search time (this impl.) | $O(nm)$ | Conservative tight bound: without the Galil rule, `A`×$m$ in `A`×$n$ takes $(n-m+1)\cdot m$ comparisons. |
| Auxiliary space | $O(m + z)$ | Excludes input strings; $z$ is the number of returned match positions. |

| Function in [`boyer_moore.py`](boyer_moore.py) | Purpose |
|:--|:--|
| `search_text(text, pattern)` | Uninstrumented in-memory search used for timing & memory benchmarks. |
| `search_text_counted(text, pattern)` | Returns `SearchResult(positions, preprocessing_comparisons, search_comparisons, alignments, total_shift)`. |
| `boyer_moore(pattern, txt_file)` / `boyer_moore_counted(...)` | UTF-8 (BOM-safe) file-based search preserving exact character offsets. |

---

## 3. Verification & Benchmark Methodology

Before any timing conclusions were drawn, the implementation was verified through three independent layers (reproducible via [`tests/test_boyer_moore.py`](tests/test_boyer_moore.py)):

1. **18,146-case exhaustive & stress correctness suite** ([`benchmark.py`](benchmark.py#L16-L42)):
   - **16,065 exhaustive binary pairs:** Every string over `{'A', 'C'}` of length $0 \dots 7$ crossed with every pattern of length $0 \dots 5$.
   - **2,000 randomized DNA pairs** (fixed seed `20261103`): Text lengths $0 \dots 200$, pattern lengths $0 \dots 80$ over `ACGT`.
   - **81 periodic boundary pairs:** `A`, `AC`, and `ACGT` repeats with $m \in \{1, 4, 8, 16, 32, 64, 128, 200, 201\}$ under full-match, start-mismatch, and end-mismatch variants.
   - **3 exact comparison-count assertions** guarding against off-by-one shift or re-comparison bugs (`69 × 32 = 2,208`, `69`, and `96` comparisons on `'A'*100`).
2. **Independent reference oracle:** `str.find` called iteratively from `prev_match + 1` to collect all overlapping matches, verified across both `search_text` and `search_text_counted`.
3. **Zero-mismatch cross-machine parity check (111/111 conditions):** Every deterministic metric (`match_count`, `preprocessing_comparisons`, `search_comparisons`, `total_comparisons`, and `positions_sha256`) in the individual Boyer–Moore telemetry run ([Nov 3, 2026](results/individual_20261103/boyer_moore_results.csv)) matches the unified team benchmark ([Nov 4, 2026](results/team_20261104/summary.csv)) with **0 discrepancies across all 111 conditions**.

### Two Benchmark Datasets (Environments Kept Strictly Separate)

| Dataset | Purpose in This Report | Machine & Python | Scope |
|:--|:--|:--|:--|
| **Team unified benchmark** (`results/team_20261104/summary.csv`) [6] | All **cross-algorithm wall-clock runtimes (`mean_ms`)** and **`tracemalloc` peak memory** [3] | Intel Core Ultra 7 265F, Windows 11, Python 3.14.6 | 111 conditions × 3 algorithms × (1 warm-up + 5 timed runs) = **1,665 timed runs** |
| **Individual Boyer–Moore run** (`results/individual_20261103/boyer_moore_results.csv`) | Deterministic **alignment counts & mean shift distances** (`alignments`, `mean_shift`) + independent timing confirmation | AMD64, Windows 11, Python 3.12.14 | 111 conditions × (1 warm-up + 5 timed runs) + 18,146 unit tests |

> **Measurement hygiene:** Timed runs include pattern preprocessing, search, and full result-list construction, while strictly excluding file I/O, correctness verification, comparison counters, and `tracemalloc`. Cross-algorithm runtime comparisons below cite the **Team unified benchmark** so all three algorithms are evaluated on identical hardware.

---

## 4. Experimental Results & Logical Deductions

### 4.1 Experiment 1: Scaling with DNA Length ($m = 32$, $n = 100\text{k} \dots 4\text{M}$)

![Experiment 1: Boyer-Moore DNA Length Scaling and Shift Efficiency](figures/boyer_moore/bm_exp1_dna_scaling.svg)
*Figure 1. Left: Boyer–Moore mean runtime (team Nov 4 benchmark) versus Naive across DNA lengths up to 4,000,000 bases ($m = 32$). Right: Mean shift per alignment remains nearly constant across sequence lengths, proving why runtime grows linearly with a shallow slope. Generated from archived CSVs via [`scripts/plot_boyer_moore_figures.py`](scripts/plot_boyer_moore_figures.py).*

| Source | DNA Length $n$ | Naive (ms) | KMP (ms) | **Boyer–Moore (ms)** | BM Speedup vs. Naive | BM Search Cmp | BM Alignments | Mean Shift (bases) |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| Random | 100,000 | 5.023 | 4.491 | **1.979** | 2.54× | 22,225 | 15,745 | 6.57 |
| Random | 500,000 | 23.777 | 20.720 | **9.302** | 2.56× | 111,708 | 79,261 | 6.53 |
| Random | 1,000,000 | 47.703 | 42.728 | **19.193** | 2.49× | 223,732 | 158,782 | 6.52 |
| Random | 2,000,000 | 101.138 | 89.620 | **38.602** | 2.62× | 447,384 | 317,603 | 6.52 |
| Random | **4,000,000** | 189.649 | 169.181 | **75.848** | **2.50×** | **893,944** | **634,308** | **6.53** |
| *E. coli* | 100,000 | 4.751 | 4.206 | **1.691** | 2.81× | 20,393 | 14,366 | 7.33 |
| *E. coli* | 1,000,000 | 46.676 | 41.572 | **17.106** | 2.73× | 204,299 | 144,934 | 7.28 |
| *E. coli* | **4,000,000** | 187.181 | 168.939 | **69.597** | **2.69×** | **817,882** | **576,783** | **7.30** |

*Table 1. Aggregated Experiment 1 metrics (each row averages 3 distinct 32-base patterns). On the independent AMD64/Python 3.12 run, Boyer–Moore scaled identically in proportion: `2.383 → 96.631 ms` (random) and `2.195 → 87.856 ms` (E. coli).*

**Logical deduction:** For a fixed pattern length ($m = 32$), Boyer–Moore's preprocessing cost ($\le 44$ character comparisons) is negligible once $n \ge 100{,}000$. Because the statistical composition of the text stays stable across prefixes, the **mean shift distance stays invariant** (`~6.53` bases on random DNA; `~7.30` bases on *E. coli*). Consequently, Boyer–Moore inspects only **~0.20–0.22 characters per text base**—nearly **6× fewer comparisons** than Naive (`~1.33/base`)—and sustains a consistent **2.50×–2.69× wall-clock advantage** all the way to 4 million bases. *(For the full three-algorithm team plot, see [`figures/team/experiment1_time.png`](figures/team/experiment1_time.png).)*

---

### 4.2 Experiment 2: Pattern Length & Sublinear Behavior ($n = 1{,}000{,}000$, $m = 4 \dots 1{,}000$)

![Experiment 2: Sublinear Shift and Comparisons per Base](figures/boyer_moore/bm_exp2_sublinear_shift.svg)
*Figure 2. Left: Mean shift distance per alignment increases from 2.93 to 13.52 bases on random DNA (and 2.76 to 10.04 on E. coli) as pattern length increases. Right: Search comparisons per text base drop far below the 1.0 linear barrier, reaching 0.104/base on random DNA at $m = 1{,}000$.*

![Team Comparison: Runtime by Pattern Length](figures/team/experiment2_time.png)
*Figure 3. Team three-algorithm runtime comparison across pattern lengths ($n = 1{,}000{,}000$) recreated from the archived November 4 CSV measurements [6]. While Naive and KMP remain flat (~42–48 ms), Boyer–Moore drops sharply as $m$ increases.*

| Source | Pattern $m$ | Naive (ms) | KMP (ms) | **BM (ms)** | BM Search Cmp | Cmp / Base | Prep Cmp | BM Alignments | Mean Shift |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| Random | **4** | 47.816 | 42.326 | **40.163** | 477,158 | 0.477 | 3.0 | 342,202 | 2.93 |
| Random | 16 | 47.224 | 43.243 | **27.192** | 313,225 | 0.313 | 18.7 | 227,144 | 4.57 |
| Random | 32 | 47.161 | 42.107 | **19.268** | 223,732 | 0.224 | 37.7 | 158,782 | 6.52 |
| Random | 128 | 46.594 | 41.584 | **16.538** | 193,106 | 0.193 | 154.3 | 137,423 | 7.40 |
| Random | 256 | 47.021 | 41.528 | **14.435** | 171,784 | 0.172 | 319.7 | 123,408 | 8.16 |
| Random | 512 | 50.363 | 44.656 | **12.396** | 129,497 | 0.129 | 637.7 | 94,219 | 12.09 |
| Random | **1,000** | 47.181 | 41.736 | **9.323** | **103,734** | **0.104** | 1,247.3 | **73,948** | **13.52** |
| *E. coli* | **4** | 47.984 | **41.879** | 43.013 | 520,894 | 0.521 | 3.3 | 364,057 | 2.76 |
| *E. coli* | 32 | 47.063 | 41.698 | **17.519** | 204,299 | 0.204 | 39.7 | 144,934 | 7.28 |
| *E. coli* | 64 | 47.607 | 42.263 | **18.654** | 219,293 | 0.219 | 80.3 | 153,124 | 7.09 |
| *E. coli* | 256 | 46.663 | 42.258 | **11.874** | 141,233 | 0.141 | 314.3 | 103,518 | 10.10 |
| *E. coli* | 512 | 46.341 | 42.078 | **14.376** | 160,633 | 0.161 | 641.0 | 112,652 | 8.88 |
| *E. coli* | **1,000** | 47.862 | 42.605 | **12.792** | **140,805** | **0.141** | 1,255.3 | **99,537** | **10.04** |

*Table 2. Experiment 2 summary across selected pattern lengths ($n = 1{,}000{,}000$). Every row averages 3 patterns.*

**Three key logical deductions from Experiment 2:**

1. **Sublinear speedup scales with shift distance, not linearly with $m$:** On random DNA, growing $m$ by 250× ($4 \to 1{,}000$) reduced Boyer–Moore runtime by **4.31×** (`40.163 → 9.323 ms`, reaching **5.06×** speedup over Naive). Yet mean shift grew from `2.93` to `13.52`—far smaller than $m = 1{,}000$. **Why?** Because DNA has an alphabet size of only $|\Sigma| = 4$. With high probability, all four nucleotides (`A, C, G, T`) appear within the last 10–15 characters of a long pattern, capping the bad-character jump on an immediate mismatch at $j = m - 1$. Larger jumps occur mainly when a trailing suffix lacks one base or when a matched suffix triggers a large **strong good-suffix** jump.
2. **Non-monotonicity on *E. coli* (`m = 64` slower than `m = 32`; `m = 512` slower than `m = 256`):** Because each length tests 3 specific genomic substrings, a longer pattern whose trailing suffix happens to contain all 4 bases closely packed (or short repeating suffixes) yields a smaller average shift (`7.09` at $m = 64$ vs. `7.28` at $m = 32$; `8.88` at $m = 512$ vs. `10.10` at $m = 256$). Longer patterns *tend* to run faster in Boyer–Moore, but monotonic decrease is **not guaranteed** for arbitrary patterns over a 4-letter alphabet.
3. **Why KMP beats Boyer–Moore at $m = 4$ on *E. coli* (`41.879 ms` vs. `43.013 ms`):** At $m = 4$, Boyer–Moore makes **2.4× fewer** character comparisons than KMP (`520,894` vs. `~1.25M`), yet finishes slightly slower. With a mean shift of only `2.76` bases, Boyer–Moore runs `364,057` outer-loop iterations—paying a Python dictionary lookup (`last.get(...)`), `max(...)` call, and index arithmetic on each shift—which outweighs the saved character comparisons in CPython.

---

### 4.3 Experiment 3: Repetitive DNA — Alignment Overhead & Missing Galil Rule ($n = 70{,}000$, $m = 32$)

![Experiment 3: Repetitive DNA Period Scaling and Alignment Overhead](figures/boyer_moore/bm_exp3_repetitive_periods.svg)
*Figure 4. Left: Repeated full-match runtime across repeat periods $p \in \{1, 2, 4\}$ (`A`, `AC`, `ACGT`), showing exact inverse-period scaling of Boyer–Moore comparisons without the Galil rule versus KMP's constant linear performance. Right: On 70,000 repeated `A` bases, end mismatch and start mismatch perform virtually identical character comparisons (~70k) yet differ by 3.24× in runtime due to 32× more alignments.*

| Repeat Unit ($p = \text{shift}[0]$) | Condition | Matches | Naive (ms) | KMP (ms) | **BM (ms)** | BM Search Cmp | BM Alignments | Mean Shift |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|
| **`A`** ($p = 1$) | End mismatch (`A`×31 + mismatch) | 0 | 60.800 | **4.619** | 6.431 | **69,969** | **69,969** | **1.00** |
| **`A`** ($p = 1$) | Start mismatch (mismatch + `A`×31) | 0 | 2.325 | **1.944** | 1.985 | **69,984** | **2,187** | **32.00** |
| **`A`** ($p = 1$) | **Repeated full matches** (`A`×32) | **69,969** | 62.740 | **3.735** | **62.030** | **2,239,008** | **69,969** | **1.00** |
| **`AC`** ($p = 2$) | End mismatch | 0 | 33.624 | 3.589 | **3.338** | 34,985 | 34,985 | 2.00 |
| **`AC`** ($p = 2$) | Start mismatch | 0 | 2.255 | 2.023 | **1.960** | 69,984 | 2,187 | 32.00 |
| **`AC`** ($p = 2$) | **Repeated full matches** | **34,985** | 32.392 | **2.979** | **31.068** | **1,119,520** | **34,985** | **2.00** |
| **`ACGT`** ($p = 4$) | End mismatch | 0 | 16.902 | 2.985 | **1.674** | 17,493 | 17,493 | 4.00 |
| **`ACGT`** ($p = 4$) | Start mismatch | 0 | 2.987 | 2.807 | **2.135** | 69,984 | 2,187 | 32.00 |
| **`ACGT`** ($p = 4$) | **Repeated full matches** | **17,493** | 17.419 | **3.085** | **14.921** | **559,776** | **17,493** | **4.00** |

*Table 3. Complete Experiment 3 breakdown at $n = 70{,}000$, $m = 32$ combining team runtimes (`summary.csv`) and deterministic alignment/shift telemetry (`boyer_moore_results.csv`). See also the A-only team bar chart [`figures/team/experiment3_time.png`](figures/team/experiment3_time.png).*

**Two fundamental algorithmic deductions from Experiment 3:**

#### Deduction 1: The Comparison-Count Paradox (`End mismatch` vs. `Start mismatch` on `A`×70,000)
Both mismatch patterns on `A`×70,000 perform almost the exact same number of character comparisons:
- **End mismatch** (`A`×31 + non-`A`): Mismatches immediately at $j = 31$ (**1 comparison**), then shifts by `1` (`max(gs=1, bc=31-30=1)`) → **$69{,}969$ alignments × $1$ comparison = $69{,}969$ comparisons**.
- **Start mismatch** (non-`A` + `A`×31): Matches 31 `A`'s before mismatching at $j = 0$ (**32 comparisons**), then shifts by `32` (`shift[1] = 32`) → **$2{,}187$ alignments × $32$ comparisons = $69{,}984$ comparisons**.

Despite making **15 fewer comparisons**, `end_mismatch` took **6.431 ms** vs. **1.985 ms** (**3.24× slower** on the team PC; `9.279 ms` vs. `2.478 ms`, **3.74× slower** on the personal PC). The cause is purely **per-alignment control-flow overhead**: `end_mismatch` executes **32× more outer-loop iterations**, `last.get(...)` dictionary probes, and `max(...)` calls, whereas `start_mismatch` spends nearly all its work inside the tight inner `while` loop. *(Contrast with Naive, where the behavior is inverted: `end_mismatch` takes `60.800 ms` with `2,239,008` comparisons because Naive scans left-to-right!)*

#### Deduction 2: Exact Period-Scaling Law of Missing the Galil Rule
On repeated full matches of a pattern with smallest period $p = \text{shift}[0]$, our Galil-free Boyer–Moore shifts by $p$ after every match and resets $j = m - 1$, re-verifying the $m - p$ characters already matched in the previous alignment. Therefore:

$$\text{Search Comparisons} = m \cdot \left(\left\lfloor \frac{n - m}{p} \right\rfloor + 1\right) \approx \frac{m}{p} \cdot n$$

Plugging in $n = 70{,}000$ and $m = 32$ matches our empirical data to the **exact integer**:
- $p = 1$ (`A`): $32 \times 69{,}969 = \mathbf{2{,}239{,}008}$ comparisons → **62.030 ms** (**16.61×** slower than KMP's `3.735 ms`)
- $p = 2$ (`AC`): $32 \times 34{,}985 = \mathbf{1{,}119{,}520}$ comparisons (exactly ½) → **31.068 ms** (**10.43×** slower than KMP's `2.979 ms`)
- $p = 4$ (`ACGT`): $32 \times 17{,}493 = \mathbf{559{,}776}$ comparisons (exactly ¼) → **14.921 ms** (**4.84×** slower than KMP's `3.085 ms`)

With **Galil's rule** [2], after a full match the algorithm remembers that the leftmost $m - p$ characters already match and stops its next right-to-left scan at $j = m - p$, reducing comparisons from $m/p \cdot n = O(nm)$ down to $\le n = O(n)$ (matching KMP's `70,000` comparisons).

---

### 4.4 Space–Time Trade-off & CPython Memory Behavior

![Space-Time Trade-off: Peak Python Memory vs Speedup](figures/boyer_moore/bm_memory_tradeoff.svg)
*Figure 5. Left: Peak traced Python allocations (`tracemalloc`, KiB) on random DNA ($n = 1{,}000{,}000$) for $m = 8 \dots 1{,}000$, highlighting the allocation jump above CPython's small-integer cache boundary ($m > 256$). Right: Boyer–Moore's runtime speedup over Naive grows steadily from 1.19× ($m = 4$) to 5.06× ($m = 1{,}000$).*

| Pattern $m$ (Random DNA, $n=1\text{M}$) | Avg Matches | Naive Peak (KiB) | KMP Peak (KiB) | **BM Peak (KiB)** | BM / KMP Ratio | BM Speedup vs. Naive |
|--:|--:|--:|--:|--:|--:|--:|
| 4 | 3,887 | 153.84 | 153.88 | 154.33 | 1.00× | 1.19× |
| 32 | 1 | 0.26 | 0.52 | 1.10 | 2.12× | 2.45× |
| 256 | 1 | 0.26 | 2.27 | 4.70 | 2.07× | 3.26× |
| 512 | 1 | 0.29 | 4.33 | 24.88 | 5.75× | 4.06× |
| **1,000** | **1** | **0.29** | **8.14** | **47.80** | **5.87×** | **5.06×** |

*Table 4. Mean peak new Python allocations (`tracemalloc`, excluding preloaded input strings and including returned position lists) alongside runtime speedup. See also [`figures/team/experiment2_memory.png`](figures/team/experiment2_memory.png) and [`figures/team/experiment2_comparisons.png`](figures/team/experiment2_comparisons.png).*

**Why does Boyer–Moore memory jump sharply between $m = 256$ (`4.70 KiB`) and $m = 512$ (`24.88 KiB`)?**
1. **Two preprocessing tables vs. one:** Boyer–Moore allocates both `shift` and `border` lists of length $m + 1$ (plus the 4-entry `last` dict), whereas KMP allocates only a single `lps` list of length $m$.
2. **CPython's small-integer cache (`[-5, 256]`):** For $m \le 256$, every entry in `shift` and `border` is an integer $\le 256$ that reuses CPython's pre-allocated immortal small-int singletons (costing only the 8-byte list pointer). Once $m > 256$, entries larger than 256 in `border` and `shift` become freshly heap-allocated Python `int` objects (~28 bytes each), causing `tracemalloc` to record a sharp jump from `4.70 KiB` to `24.88 KiB` ($m = 512$) and `47.80 KiB` ($m = 1{,}000$, **5.87×** KMP's `8.14 KiB`).
3. **Output dominance on short patterns ($m = 4$):** At $m = 4$, ~3,887 random matches (and ~4,500+ on *E. coli*) dominate peak allocation (~154–184 KiB) identically across all three algorithms.

---

## 5. Engineering Trade-offs & Practical Decision Matrix

| Workload Profile | Recommended Algorithm | Why (Supported by Measurements) |
|:--|:--|:--|
| **Long random or genomic DNA** with medium/long patterns ($m \ge 8$) | **Boyer–Moore** | Sublinear skipping yields **2.5×–5.1×** faster execution and up to **12.9× fewer comparisons** than Naive, at a modest `< 48 KiB` memory cost. |
| **Highly repetitive / tandem-repeat DNA** with many overlapping full matches | **KMP** *(or Boyer–Moore + Galil rule)* | KMP guarantees $O(n + m)$ comparisons (`3.735 ms` vs. `62.030 ms` on `A`×70k). Without Galil's rule, Boyer–Moore degrades to $O(nm)$. |
| **Very short patterns** ($m \le 4$) in Python | **KMP** (or benchmark target inputs) | Short shifts (`2.76` bases on *E. coli*) fail to amortize Boyer–Moore's per-shift dictionary/control overhead (`43.013 ms` vs. KMP `41.879 ms`). |
| **Zero-preprocessing reference baseline** / tiny memory budget | **Naive** | Minimal code and `< 0.3 KiB` overhead (excluding matches), ideal as a correctness oracle or for tiny inputs. |

### Limitations & Future Work

- **Single language & hardware:** Python interpreter overhead amplifies per-alignment costs (dict lookup, loop dispatch) relative to compiled C/Rust implementations, where Boyer–Moore's branch behavior and SIMD-friendly bad-character heuristics differ.
- **No Galil optimization yet:** Adding Galil's matched-prefix bound to `boyer_moore.py` is the direct next step to achieve worst-case $O(n + m)$ comparisons while retaining sublinear average performance.
- **Exact single-pattern matching only:** Production genomics aligners (e.g., BWA, Bowtie2) handle millions of queries and sequencing errors via FM-index / suffix-array indexing and approximate alignment rather than single-pass exact search.

---

## 6. Individual Contribution (Seokjin Lee)

Within **Algorithms Group Project D1**, my responsibilities covered:

1. **Full Boyer–Moore Implementation (`boyer_moore.py`):** Designed and implemented both the uninstrumented timing path (`search_text`) and the deterministic comparison/alignment/shift-instrumented path (`search_text_counted`), supporting both UTF-8 file search and in-memory benchmark interfaces with full overlapping-match preservation.
2. **Shift, Overlap & Correctness Verification (`benchmark.py`, `tests/test_boyer_moore.py`):** Built the **18,146-case** exhaustive, randomized, and repetitive test suite plus 3 exact comparison-count invariant checks, and verified input byte integrity (SHA-256) and duplicate-file equivalence across all 82 input files.
3. **Shift Telemetry & Runtime Analysis:** Collected alignment-count and mean-shift telemetry across all 111 experimental conditions, uncovering the **end- vs. start-mismatch alignment-overhead paradox**, the **4-letter alphabet non-monotonicity**, and the **exact $m/p$ period scaling** of missing the Galil rule.
4. **Presentation & Recording:** Authored the Boyer–Moore slides, trace examples (`ACGAACGT` / `ACGT`), and recorded the Boyer–Moore and comparative analysis narration for the final team presentation video.

**[Watch the Final Team Presentation Video](https://drive.google.com/file/d/1c0qqhO_-0Qnu68kz-zjAbLAVQG3z4FV9/view?usp=sharing)**

---

## 7. Repository Structure & Reproducibility

```text
.
├── README.md                                  # This technical blog & Boyer-Moore analysis
├── boyer_moore.py                             # Full Boyer-Moore implementation (BC + Strong GS, no Galil)
├── benchmark.py                               # 18,146 correctness tests + 111-condition individual benchmark
├── examples/
│   └── boyer_moore_demo.py                    # Step-by-step shift trace & repetitive-DNA demo
├── tests/
│   └── test_boyer_moore.py                    # Unit tests + 111-condition team/individual CSV parity check
├── scripts/
│   └── plot_boyer_moore_figures.py            # Pure-stdlib SVG chart generator from archived CSVs
├── figures/
│   ├── boyer_moore/                           # 4 Boyer-Moore deep-dive SVG charts
│   └── team/                                  # 5 archived English team comparison charts
├── results/
│   ├── individual_20261103/                   # Nov 3 Boyer-Moore telemetry (alignments, mean_shift, metadata)
│   └── team_20261104/                         # Nov 4 unified team summary & condition definitions
└── data/                                      # Frozen random, E. coli, and synthetic repetitive DNA inputs
```

### Running Locally (Python 3.10+, Standard Library Only)

```bash
# 1. Run the step-by-step shift trace & repetitive-DNA demonstration
python -B -X utf8 examples/boyer_moore_demo.py

# 2. Run the full verification suite (18,146 test pairs + shift invariants + 111-condition CSV parity)
python -B -X utf8 tests/test_boyer_moore.py

# 3. Search any UTF-8 text file directly from the CLI
python -B -X utf8 boyer_moore.py "ACAC" data/text_repeat_AC_n10000.txt

# 4. Regenerate all 4 Boyer-Moore SVG figures from the archived CSV data
python -B -X utf8 scripts/plot_boyer_moore_figures.py

# 5. Re-run the full 111-condition individual benchmark (writes to results/)
python -B -X utf8 benchmark.py --source data --repeats 5
```

---

## 8. References & Acknowledgments

1. **Boyer, R. S., & Moore, J. S. (1977).** [A Fast String Searching Algorithm](https://doi.org/10.1145/359842.359859). *Communications of the ACM*, 20(10), 762–772.
2. **Galil, Z. (1979).** [On Improving the Worst Case Running Time of the Boyer–Moore String Matching Algorithm](https://doi.org/10.1145/359146.359148). *Communications of the ACM*, 22(9), 505–508.
3. **Python Software Foundation.** [`tracemalloc` — Trace memory allocations](https://docs.python.org/3.14/library/tracemalloc.html). *Python 3.14 Documentation*.
4. **NCBI RefSeq.** [*Escherichia coli* str. K-12 substr. MG1655, complete genome — NC_000913.3](https://www.ncbi.nlm.nih.gov/nuccore/NC_000913.3).
5. **Knuth, D. E., Morris, J. H., Jr., & Pratt, V. R. (1977).** [Fast Pattern Matching in Strings](https://doi.org/10.1137/0206024). *SIAM Journal on Computing*, 6(2), 323–350.
6. **Algorithms Team D1 (2026).** [Team Report: DNA Pattern Search](https://github.com/Boseok329/Algorithms_2026_2_DNA-Pattern-Search/blob/main/TEAM_REPORT.md) — Archived November 4, 2026 benchmark dataset ([`summary.csv`](results/team_20261104/summary.csv), [`conditions.csv`](results/team_20261104/conditions.csv)).

**AI Assistance Disclosure:** AI coding assistants were used to help organize this repository, generate the reproducible SVG plotting script, and polish the English technical blog prose. All algorithm code (`boyer_moore.py`), 18,146-case verification tests (`benchmark.py`), shift/alignment telemetry, and reported measurements come directly from the verified Team D1 experimental artifacts.

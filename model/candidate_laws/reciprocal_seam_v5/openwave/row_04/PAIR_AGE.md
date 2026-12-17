# Can the second holder date the same signal?

**OW-04 · 2a and 2b.** All 352 second holders recover the first holder's
visit number at five stops from their charge rates. At three other stops
some rates fit several ages. Comparing the lengths of two runs rejects
all 352 interrupted controls.

[First detector](PAIR_WINDOW.md) · [Registration](PAIR_SITES.md) ·
[Second detector counts](pair_age.json) · [Reader](pair_age.py) ·
[Tests](test_pair_age.py) · [World preparation](https://ldc.floatingpragma.ai/v5/?mode=world&view=replays&study=paired-charge)

## Compare local clocks

Start with A = 1510228861 and B = 1510228858, then use every registered
pair. Seven receivers locate A. Terminal loads and reciprocal appointments
identify B even when another home shares its map position. The different
charges reveal a reversal at either end. Each shared contact adds one visit
on each clock. Count from release on fresh copies with the exterior fixed.

Give the reader A's reversal counts at 1 and 2. For each of B's rates
hide its visit number. Report **every** age 0 through 257 that fits. Use
the same range for both trial denominators. The reader receives no
charge difference, opening time, angle or later rate from A. Unmask B's
counts after the search. Each rate uses separate terminal experiments.

| B's stop | Unique matches out of 352 | Largest set of allowed ages |
|---|---:|---:|
| 3, 11, 37, 61, 103, each | 352 | 1 |
| 6 | 206 | 64 |
| 20 | 206 | 65 |
| 257 | 223 | 2 |

The correct count survives in all 2,816 comparisons. If a constant rate
and offset relate the clocks, the unique matches at 3 and 11 force
rate one and offset zero. This predicts the other 2,112 comparisons
within their intervals. Nonlinear relabellings can remain ambiguous.
At equal prices with a quarter turn, visits 3, 7 and 11 agree exactly.
That control loses the calibration.

**One earlier reading matters.** Record the order once after visit
one and discard the answer. At 257 the resulting rate fits no free age
for 206 pairs and only age 1 for the other 146. The free stop at 3 fits
only 3. If B reports that the interrupted trial ran for more visits than
that free trial, no increasing assignment of the two ages survives.
This compares *durations* on B's local records. Knowing which trial
was performed first would be insufficient.

## Error bound

For A's first two rates $p,y$ use $c=y/(2p)-1$, $a=2p/(1-c)$ and
$p_k=a(1-T_k(c))/2$ with the Chebyshev polynomial $T_k$. Bound $c$
using opposite endpoints of the two rate intervals, then bound $a$ over
that box. All $|c|\le1/125$. Since $|T'_k|\le k/\sqrt{1-c^2}$ and
the true $a\le1$, a safe error is $\delta a+1.001k\delta c/2$. The
reader uses integer bounds in units of $2^{-64}$. Each rounding error
in the cosine recurrence propagates by a sine ratio of modulus below
2. With central amplitude below 2, $2k+1$ units cover that recurrence
and the final rounding. Use A's original intervals at 1 and 2. Tests
independently enclose the v5 rates at all 90,816 pair and age choices.

For 3,872 rates use half-widths $1.68\,10^{-7}$ at $2^{48}$ trials and
$2.686\,10^{-6}$ at $2^{40}$. Both round up the simultaneous 99.9%
Hoeffding allowance plus $10^{-10}$ under independent Bernoulli sampling
within each setting. This is a retrospective comparison on the same
[simulated spectroscopy](https://github.com/muellerberndt/large-defect-collider/blob/065f49e7f5da51c2cf2b5bc5f5151d0d3a3e820c/docs/LSS/data/reciprocal_seam_v5/world/mass-pairs.json)
as the first detector. Only the starts are archived Level 202 observations.
Job `20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
No duration in seconds or shared clock outside a pair follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
python -B -m "$p.pair_age"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_pair_age"
~~~

Append `--source "$LDC/docs/LSS/data/reciprocal_seam_v5/world/mass-pairs.json"`
to the first Python command to check extraction.

# Can all seven receivers check the hidden preparation?

**Eight writes per copy is the shortest horizon that clears 83% success
on a fresh question from observer 0 with replies to all seven.**
Following each copy for at most seven writes gives under 82.6% success.
Asking at release and write eight gives over 84.6%. These tests use one
binary charge detector, serial releases, a supplied clock correspondence
and free resets. The archive establishes the addresses and dependency bounds.

[Seven journal extracts](clock_coverage.json) · [Three schedules and stationary controls](reply_span.md) · [Replay and inequalities](test_reply_coverage.py)

## 2a → 2b · Transfer to the shared guide

Use [group 5, entry 21352](clock_coverage.md), Level 202 r13952, release
`20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Use only seats 2,3,4 at offsets **1596140380, 1596140374, 1596140505**.
At either uniform field −1 or 0, keep one lower on these seats, park
the other contacts and retain every electric price. Priorities 11 then
12 reproduce the two turns on entry 1235 up to scalar phases. The
check restricts the full eight-seat generators. Thus both stationary
mixtures and all three first-hit distributions transfer. These are
prepared follow-ups. The archived loads here are 0,0,1, with no record
of the stationary mixtures or of a run of this instrument.

As in [the clock test](clock_coverage.md), allow every dependency
opportunity, matched local indices, one continuing write per productive
interval and zero apparatus and reset delay. Send one aggregate answer
from seat 4. Its latest eligible index is the receiver's horizon less its
first receipt distance, **11,380** for observer 0 and at most **5,246**
to reach all seven. Observer 0 has all three reports at 2,574. A fresh
choice then can reach all three by index 5,148. This is a common start
for the three holders. A prearranged experiment can start at index zero.

## 2a · An attainable discrimination in this budget

Fix either calibrated field. A hidden coin selects one stationary
preparation for all independent copies. Keep first-hit results on
schedules (4), (2,4,6), (0,2,4,6) in **writes**. Reserve 16 writes per
set even after early hits. With 320 sets the 5,120 writes fit both a
prearranged panel test and a fresh choice with a reply only to 0.

On each longer schedule count a first hit at its **third question**
(write 6 or 4 respectively), retaining every attempt. At either field
the 640 trials have rates above .15560 on plus and below .09425 on
minus, allowing .000005 absolute error per joint rate. Choose plus
at 79 or more. The two worst binomial tails are below .00916 and
.00870. The unprobed snapshots alone have identical rates. This
decision tests the named alternative. It gives no comparable precision
for reconstructing an arbitrary preparation from the eight frequencies.

## 2a · Why seven writes per copy fall short

Only 98 writes remain for a fresh choice with replies to all seven.
Allow any finite adaptive policy using seat 4's sharp presence question,
waiting, aborting and restarting, up to write seven on each copy.
A hit fixes the subsequent preparation. Before a hit, the only prior
outcomes are misses. Odd writes fold onto the preceding even write
because turn 23 commutes with the question. Stationarity removes any
initial full sweeps. The possible paths are therefore prefixes of
(0,2,4,6), (0,2,6), (0,4,6) and (0,6). Require the first question and
the next one if two writes later to have exactly identical conditional
laws on the two preparations, as [proved here](reply_span.md).

For conditional hit rates x,y write ρ=.9972. At the first informative
question at effective write t the test checks the affinity
√(xy)+√((1−x)(1−y)) ≥ ρᵗ. A further question costs two more writes
and has affinity ≥ ρ². Allow 10⁻⁶ error per informative conditional
rate. Thus the product of affinities on every path is ≥ ρ⁹⁸.
At each node normalize the two square-root products by their sum to
give transition probabilities. Under this tree law the expectation of
the product is exactly the affinity of the terminal transcript laws.
Cauchy–Schwarz therefore bounds fair-prior success by
(1+√(1−ρ¹⁹⁶))/2 < .826. Private randomization preserves the bound.
Parallel copies, extra settings, early questions sent before identifying
the guide, or new message and clock assumptions require their own test.

## 2a · Two questions at the shortest successful horizon

At release ask 4. After a miss keep both alternatives coherent, wait
without intermediate questions and ask again at write eight. The
joint miss-then-hit probability per launch **reverses** the earlier
ordering.

| Field | Plus | Minus |
|---:|---:|---:|
| −1 | .199018 | .401055 |
| 0 | .208613 | .396259 |

Allow .000005 error per joint rate. Plus stays below .20862 and minus
above .39625. A release miss has probability exactly 2/3 on both.
Restart immediately on a release hit. Keep every result and stop after
12 release misses or 32 starts, whichever comes first. This uses at
most 96 writes. If short of 12 misses, guess fairly. Otherwise choose
**minus** for six or more second hits. The shortage probability is
Pr[Bin(32,2/3)<12] < .000188. Conditional on completing the sample,
the 12 answers are independent with rates bounded by the respective
joint bounds times 3/2. The exact binomial tails including the fallback
give fair-prior success above .846. Single snapshots carry no distinction.

With prearrangement reserve eight writes on every attempt, even a release
hit. For 130 launches choose minus at 39 or more joint hits. Either error
is below .009 in 1,040 writes. Both decisions compare just these two
preparations on fresh copies.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_reply_coverage"
~~~

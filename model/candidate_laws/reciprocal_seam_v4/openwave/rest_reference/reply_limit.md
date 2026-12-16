# How much can later questions help?

**2a → 2b.** With 98 writes to answer all seven receivers, seat 4
does best among fixed pairs by asking at release and write eight.
Even allowing arbitrary serial schedules and early restarts, fair-prior
success stays below 92% for this detector.

Use [the same seven receivers, guide and clock assumptions](reply_coverage.md).
On Level 202 group 5, entry 21352 (manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`),
the supplied clock correspondence leaves indices 5148 to 5246.
These are predictions for prepared follow-ups. Fix one known uniform
field, the same hidden choice of [stationary mixture](reply_span.md)
on every independent copy and the sharp presence question on seat 4.
Allow free launch checks and resets on aligned two-turn releases.

| Field | HIT at 8 given MISS at 0, plus / minus | Best fixed pair success | Any serial schedule |
|---:|---:|---:|---:|
| −1 | .298527 / .601583 | .86452035 | < .91743 |
| 0 | .312919 / .594388 | .84614962 | < .89994 |

A release HIT has identical probability 1/3 and leaves a known ray.
Retain it and retry. For each fixed pair (0,2k), k from 1 to 49,
compare the two binomial likelihoods on ⌊49/k⌋ release misses.
The table gives the ideal supremum with unlimited launch retries.
For k=4 choose **minus** at six or more second HITs out of twelve.
Every other fixed pair gives below .718. The [32-start control](reply_coverage.md)
includes shortage and rate errors.

## Why even adaptive timing has a limit

One sweep costs two writes. A question at an odd write commutes back
over turn 23 to the preceding even write. Remove duplicate questions,
initial stationary sweeps and questions after a HIT, which yield no
further information. Giving each restart a free release MISS can only
help. In the two-dimensional MISS space the conditional preparations
are R± = I/2 ± 3NXN/4, with N the MISS projector and X the stationary
contrast. Their difference is traceless with eigenvalues ±e, where
e² = tr((R+ − R−)²)/2. For any positive effect on that copy its
probabilities obey |p+ − p−| ≤ e(p+ + p−), so

    √(p+ p−) ≥ f (p+ + p−)/2,    f = √(1−e²) > .936.

For each field let α be the fourth root of the binary affinity
√(xy)+√((1−x)(1−y)) for the two conditional rates x,y in the table,
using unrounded values. Fix any deterministic schedule on one copy.
Only the all-MISS branch continues. For its subset of questions at
sweeps 1 through 6 let s be the last such sweep (zero if none), a±
the surviving probabilities and

    A = ∑ first HIT at t≤6  √(p+(t) p−(t)) α^(−t).

The [192-bit interval check](test_reply_limit.py) verifies all 64 subsets.

* Stop or restart there. A + √(a+ a−) α^(−s) ≥ 1. Equality holds by
  definition for no questions or only sweep four. All others exceed 1.005.
* Ask at least once later. Every remaining outcome costs at least seven
  sweeps and is an effect on the original R±, including the earlier misses.
  The weighted affinity is at least A + f(a+ + a−)/(2α⁷) > 1.004.

Thus the sum of outcome affinities weighted by α to the negative cost
is at least one for every copy. Induct on remaining sweeps n. After an
outcome costing t, the continuation has affinity at least α^(n−t),
so the whole transcript has affinity at least αⁿ. Empty restarts can
be discarded. Private randomization cannot improve the success bound.
Cauchy–Schwarz bounds total variation by √(1−affinity²), giving the
last column as an upper bound on (1+√(1−α⁹⁸))/2.

This bound uses the exact ideal laws. A tiny difference in release HIT
rates can accumulate with free starts. Parallel storage, different
measurements and longer clock windows are outside the claim.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_reply_limit"
~~~

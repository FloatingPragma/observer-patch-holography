# Can a hidden order record escape the late check?

**OW-04 · 2a and 2b.** At visit **103** the second home on each of
the [352 complete pairs](PAIR_SITES.md) rejects every schedule that
copies the charge order at least once before the stop, provided the
schedule is chosen independently of the answers. The copy times can
vary across repetitions. At visit 257 this discrimination can fail.

[Calculation](pair_interruptions.py) · [Bounds](pair_interruptions.json) ·
[Independent checks](test_pair_interruptions.py)

## What the holders compare

Use the [first](PAIR_WINDOW.md) and [partner](PAIR_AGE.md) reports
from the same Collider bank, Level 202 v5 job `20261216-v5-r13952-02`,
shot zero. The receipt repeats both digests. The seven receivers
identify the first home and the local terminal loads identify its
partner. These are retrospective tests on simulated continuations.
Start in the archived sharp order. Keep the exterior fixed and count
each shared visit from release on both local clocks. No proper duration
is inferred.

Use the first home's free reversal rates at one and two to calibrate
the common two-order unitary. Ask the partner on fresh runs for the
reversal frequency at 103. With probability f the trial has one or
more sharp order records at visits 1 through 102, with every answer
retained in the denominator and no feedback. Otherwise it is free.
The alternative supplies only those records, with the same visits,
price and terminal detector. No copy dates are given to the reader.

| Charge difference in thirds | Pairs | Least guaranteed increase given a copy | Upper f from early calibration | Upper f also using first home's free 103 |
|---|---:|---:|---:|---:|
| 1 | 146 | .00005323 | .688 | .0086 |
| 3 | 60 | .00429398 | .0081 | .00010 |
| 4 | 146 | .01039122 | .0031 | .000040 |

Bounds apply per pair. Charge only groups the results. The final column
requires a trusted free reference at 103. For equal independent phase
damping after each intermediate visit, multiplying the off-diagonal
by a real factor $0\le r\le1$ is exactly the unread-copy channel with
copy probability $1-r$. Thus $f=1-r^{102}$ and the last column requires
$r>.999915$ throughout. This is a sensitivity bound under that model.
The simulation did not observe an environmental damping rate.

## One odd segment suffices

For a free segment of length n write $z_n=1-2p_n=1-A+A\cos(n\omega)$
for its reversal bias. A sharp record restarts the pair in one of
the two orders. Both have the same flip probability. For any fixed
list of records the final bias is therefore the product of the segment
biases. Nonempty lists at 103 have some odd segment of length at most
101. All other factors have modulus at most one.

Write $\omega=\pi/2+d$ on the equivalent integer-visit branch.
The early rates give $0<\sin d=1-p_2/(2p_1)<.008$,
$A=2p_1/(1+\sin d)$, and $103d<\pi/2$. For odd lengths through 99
the absolute bias is at most $1-A+A\sin(99d)$. At 101 it is
$|1-A-A\sin(101d)|$. Subtract these bounds from
$z_{103}=1-A+A\sin(103d)$ and divide by two. The increase in reversal
probability for every nonempty list is at least

$$g=\min\{A\sin(2d)\cos(101d),\ 1-A+A\sin d\cos(102d)\}.$$

The calculation uses rational intervals and
$\cos(kd)\ge1-k^2\sin^2d/(1+\cos d)$ with $\cos d>.9999$.
Use the [simultaneous allowance](PAIR_AGE.md#error-bound) of
$1.68\times10^{-7}$ per rate at $2^{48}$ trials. Divide the partner's
upper rate minus the free lower rate by the lower bound for g. Use
either the early forecast or the matched reference. The 99.9% coverage
assumes the stated Bernoulli sampling within each setting. These are
the same reported trials, without extra evidence from resampling.

## When the inference fails

* At **257**, a single copy can increase or decrease the terminal
  probability for charge differences 1 and 4. A mixture of two such
  dates can match the free rate. The [fixed copy after visit one](PAIR_WINDOW.md)
  remains distinguishable.
* At **103**, record at 101. Record again at 102 only after a reversal
  at 101, or only after no reversal. With $v=p_{101}$ and
  $h=2p_1(1-p_1)$ the two rates are $(1-v)p_2+v(1-h)$ and
  $(1-v)h+v(1-p_2)$. They bracket the free rate by over .07 on
  every pair. An answer-dependent mixture can match that one rate
  despite always taking a record. This controller is a counterexample
  to dropping the independence condition. It need not match other stops.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
.venv/bin/python -B -m "$p.pair_interruptions"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pair_interruptions"
~~~

# Can two stations measure each other’s time?

**Each station decoded the other’s interval on 43 of 48 fresh
spheres.** Home 1 and home 11 each sent two bursts. Each receiver
used its own noisy record to distinguish a separation of 95 from
97 transmitter writes. Both launch times were hidden within the
[specified windows](MAIL.md). The receivers could then compare
their answers to the actual contact words. They were both right
in 38 histories.

This tests [Unison Relay](../README.md) unchanged on the smallest
sphere. Spindle remains the reference. The final law has yet to be
found. Here is how the tests connect.

| Question | Answer on these records |
|---|---|
| Does either receiver need a matched copy of the other experiment? | [No for the burst interval](MAIL.md). The tiny change from [one offer](LATE_PROOF.md) uses paired controls or a calculation of the mean. |
| Can the two stations maintain different clock rates? | The [finite comparisons](DELAY.md) allow a range. If one stationary clock comparison describes arbitrarily late reciprocal interventions with bounded launch advances, the rates have to agree. |
| Does added electric cost change the clock? | [The transported hand](CLOCK.md) and the timed return are unchanged by a pure gradient during the hold. The [reversal control](FLIP.md) changes the return at the same initial cost. |
| Can the return select gravity? | A [late gate](DELAY.md) rules out some proposed mass profiles under a particular clock, placement and speed calibration. Flat and curved examples remain. |
| Does the source change free motion? | [Some transfers change](RELEASE.md). The signed prediction fails. [Changing one detector draw](HAND.md) can change the next movement. |

## 1 · Add a measured contribution to the same repair

The [plan](PLAN.md) surrounds eight homes by six contacts. First
transfers on those contacts write a gradient $qw$, with
$q=-1,0,1$ and $w$ the oriented boundary of the eight homes.
At the same time a signed unit moves on edge 0. Home 11 can later
answer through one of two exits. These are controlled initial
loads, offers and instrument settings. The apparatus holds the
remaining double and vacancy apart. Every restriction ends before
the run settles. Each active write advances the origin's modular
reference by $\pi/(6\ln3)$. The later delivery of a copy does
not time the original repair.

The [finite identity](CLOCK_BOUND.md) gives an extra $q^2/2$ in
the electric kinetic term through write 36. All ring forces agree
across the three arms as long as the later transfers agree. This
adds a measurable term without imposing a clock change.

**Can the periodic scalar tell the sources apart?** In the
[dual description](../strings/SCALAR.md) the central electric
means modulo one give differences of a circle coordinate. The
entire gradient is integer valued. All three source settings
therefore give identical circle differences on these held
comparisons. On the [24 reciprocal trials](two_way.json) the
largest residual in the exponentiated paired closes is below
$6\times10^{-14}$. The full electric meters separate the settings.
This comparison identifies information lost by keeping only the
circle. It gives no independently measured spatial radius or tower
of compact momenta.

## 2a · Estimates from one record at a time

In 64 fresh triples let $p_k$ be the received vector of raw closes.
Estimate $q$ using $m=\sum_{k=1}^{36} w^\top p_k/(6\cdot36)$.
The variance is $3/(6\cdot36)$. Estimate the contribution by
$(m^2-\operatorname{Var}m)/2$. For these estimates the reader
gets the declared cut and the received meters. It gets no source
sign. The arms within a triple share errors, so there are 64
independent preparations per column.

| Source | Mean estimate of $q$ | Mean estimated cost | Correct at thresholds ±0.5 | Covered by nominal 95% interval |
|---|---:|---:|---:|---:|
| −1 | −0.99365 | 0.49406 | 64/64 | 62/64 |
| 0 | 0.00635 | 0.00041 | 64/64 | 62/64 |
| +1 | +1.00635 | 0.50676 | 64/64 | 62/64 |

Separately, home 1 knows the gate and its own first pulse.
Its [local reader](read.py) compares the expected reply waveform
with four alternatives using only its local imaginary loop channels,
closes and next offer midpoints. On the neutral arm of each triple
the summed log likelihood advantages are 64.54 over no reply,
221.07 over the other exit, 75.99 over one write early and
42.38 over one late. The expected reply wins in 46, 55, 49
and 48 of the 64 individual comparisons respectively. All four
totals exceed the planned $\log 100$. On the controls the reply
changes all six source contact meters. The initial outgoing pulse
alone has zero contrast on one of the six. See the [full
results](read.json) and the [separate timing experiment](MAIL.md).

## 2b · What observers can share

Every receiver checked the same 20 origin histories after
settlement. Counts in these panels include controlled repetitions,
including repeated detector thresholds. The fixed settings and
shared errors make many comparisons dependent. Counts are executions,
never a count of independent universes. The first panel has 266
distinct active commitments among 366 runs.

| Preparation | L0 settlements | Active writes | Receipts | Delivered records |
|---|---:|---:|---|---|
| Initial controls, triples and clock calibration | 366 | 15,298 | [Seals](receipts.json) | [Tapes](belt.npz) |
| Reversed loads | 192 | 8,283 | [Seals](mirror_receipts.json) | [Tapes](mirror.npz) |
| Detector interventions | 56 | 2,703 | [Seals](hand_receipts.json) | [Tapes](hand.npz) |
| Late response | 18 | 4,823 | [Seals](wait_receipts.json) | [Tapes](wait.npz) |
| Two directions | 24 | 3,440 | [Seals](two_way_receipts.json) | [Tapes](two_way.npz) |
| Independent messages | 48 | 8,350 | [Seals](mail_receipts.json) | [Tapes](mail.npz) |
| Hidden intervals | 48 | 8,204 | [Seals](interval_receipts.json) | [Tapes](interval.npz) |
| Total | 752 | 51,101 | 15,040 seals | |

The [clock proof](TwoWay.lean) and [signal calculation](LATE_PROOF.md)
constrain interpretations of these comparisons. The conditional
centre and wall placements in the [gravity test](DELAY.md) go
beyond what the contacts establish. Identifying stress, calibrating
proper time and locating the receiver independently are still needed.
No change of a physical volume, freely moving particle or gravitational
coupling is established by these records.

## Reproduce

Run from the repository root with the Collider checkout alongside
it. The drivers use its pinned kernel at every pass, check the
opposite legal replay, audit delivery at all 20 homes and compare
new tapes and seals to the archived ones. The readers and tests
work from the archives.

~~~sh
base=model.candidate_laws.unison_relay.belt
for task in runs mirror_runs hand_runs wait_runs two_way_runs mail_runs interval_runs
do
    python -B -m "$base.$task" ../large-defect-collider
done
for task in read clock flip release hand delay wait two_way mail interval
do
    python -B -m "$base.$task"
done
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/belt
cd Lean
for proof in Belt Delay Wait TwoWay
do
    lake env lean -DautoImplicit=false "../model/candidate_laws/unison_relay/belt/$proof.lean"
done
~~~

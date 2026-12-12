# Four comparisons determine the whole two-copy detector

[A free electric signal](../ray/README.md) gives a zero determinant for the specified charge tag. The same decisions against a different tag give a positive determinant.

**Three zero clicks and one rate of 9/64 force every later response**
of a fixed two-copy colour reader with the inputs below. Even at equal
total rejection, the predicted rates on three further comparisons are
3/64, 1/16 and 1/25. Replaying the exchanges gives all three.

This fixes the interval of the [continuation chart](../../README.md)
up to a single common unit if the squared local interval is proportional
to the click probability. Its stationarity and zero null focusing then
follow algebraically. It remains open whether physical signals and
proper clocks of the same observers use this interval.

[Question](DESIGN.md) · [Counts](record.json) · [Exact matrix certificate and replay](read.py) ·
[Independent checks](test_read.py) · [Scalar proofs](Detector.lean)

## What the reader is allowed to see

Use the [three-colour path](../../reference/README.md) a–b–j–w with
observer 0 at a = 1597151118, b = 1597151106, j = 1597150785 and
w = 1597150787. At the start of the interval select the specified word
and the active two-colour subspace A,B at home, preserving coherence.
Keep the preparation and rejection statistics. At the end, on each
of two independent trials, the inputs to the detector are just

* the flag indicating whether the trial survives the entire interval,
* the home colour.

A different observer can audit the input counts. The detector gets
no word name, frame command, prior fraction, rejection time or third
reference register. It returns a binary answer with a fixed effect
0 ≤ E ≤ I on the two flagged colours. This allows joint measurements
and a fixed private apparatus. The histories are kept outside this
interface.

For an interval with initial and final [report tables](../../README.md#which-continuations-exist)
A₀ and A₁, put u = tr A₀. The two flag blocks are K = A₁/u for
retained and L = (A₀−A₁)/u for rejected. Thus the input is
σ ⊗ σ with σ = diag(K,L). The denominator is the number of active
trials at the start. Discarding a rejected trial would change it.

## The four preparations

Start each calibration at K + L = I/2. The reference-level trial
count before restricting to active colours is recorded separately.
Use one j visit at π/3 in the [reference apparatus](../../reference/read.py).
A survives with weight 1/4 and B with weight one. Rotate the two
home colours together in each matched pair by I, G² or G before the
reader. The [port operations](../../reference/README.md#what-happens-on-the-contacts)
therefore give three rejection lines A, B and H = (A+B)/√2. For
the fourth preparation add a b visit at π/3 with no home turn.

On two rejected samples apply phase i to B on the first copy, use
the [registered exchange](../../../read.py) through π/2 and read
the order AB. Any other flags yield no click. The reader requires
storage of two samples, a phase reference and the booked joint visit.
The two-sample setting and selection are supplied. The script runs
each pair of rejection branches before summing and checks the same
probability from separate sign measurements. These are simulated
probabilities without sampling error.

| Input | Rejected block L | Both rejected and order AB |
|---|---|---:|
| First line | (3/8) P_A | 0 |
| Opposite line | (3/8) P_B | 0 |
| Superposition | (3/8) P_H | 0 |
| Balanced loss | (3/8) I | 9/64 |

Here P denotes projection on a line. For the last row each rejected
colour has weight 3/8. Each unlike order gives the click with
probability 1/2. No detector formula is assumed in the following
inference from the four readings.

## Why every fixed reader giving these answers agrees

A positive effect with zero probability on a preparation annihilates
its support. For the three zero readings, each K = I/2 − L is strictly
positive. Therefore E vanishes on both-retained inputs. Two distinct
rejection lines already remove both mixed flag sectors. On the two
rejected colours the three vectors AA, BB and HH span the symmetric
subspace. Only the antisymmetric line (AB−BA)/√2 survives.

Let P project onto that line in the both-rejected sector. It follows
that E = λP, 0 ≤ λ ≤ 1. The fourth input is (9/64)I on this sector,
so the recorded rate forces λ = 1. For arbitrary L, contraction on
the antisymmetric line gives

    Pr(click) = det L.

This identifies the whole operator on the 16-dimensional input.
With any one zero comparison omitted, a symmetric projector passes
the other three. The [rational check](read.py) gives respectively
3/32, 3/32 and 9/128 on the omitted tests. Without the positive
comparison the gain λ remains unknown.

## What follows for the chart

Let Δu be the lost fraction and Δv the three lost signed sums, all
per original active trial. Since L = (Δu I + Δv·σ⃗)/(2u) in the Pauli
basis, the [exact exchange check](test_read.py) gives

    4 Pr(click) = (Δu² − |Δv|²)/u².

This is a finite probability, including for a large step. Under the
local interval identification, only its quadratic differential gives
the squared elapsed interval. On stationary comparisons x = v/u is
fixed. The square root integrates to √(1−|x|²) log(u₀/u₁) in the
common unit. A halving at the centre gives log 2, while the square
root of the single finite reading gives 1/2.

Simultaneously rescaling all reports leaves the quadratic form
unchanged. In the notation of the [local vacuum test](../README.md),
F = u f with constant positive f. The null contraction of Ricci is
zero, and the metric has constant sectional curvature f². The detector
has no further setting that can vary f with direction or radius.
This fixes the statistical geometry. Transferring it to physical
geometry still requires that physical light follow this cone and
that one common conversion of this local statistic give proper
intervals. For example a central halving in T proper seconds would give
Λ = 3(log 2)²/(cT)². The [equal-exposure comparison](../README.md#can-equal-work-calibrate-the-central-interval)
already excludes one such assignment.

## Predictions and limitations

The following three words each reject half the active trials at
the beginning of their interval. No one of them entered the matrix
certificate. The stationary comparison starts after a j visit at π/3
and has |v|/u = 3/5.

| Visits on the interval | Two rejection weights | Predicted and replayed click |
|---|---|---:|
| j at π/3 and b at π/6 | 3/8, 1/8 | 3/64 |
| j and b at π/4 | 1/4, 1/4 | 1/16 |
| Stationary half, j and b at π/4 | 1/10, 2/5 | 1/25 |

A detector also told the initial radius r could keep each click
with probability 1−r²/2. This passes every calibration and would
return 41/1250 on the stationary half. Reversible frame rotations
alone cannot exclude it. Matching a rejected label only with an
identical label also spoils the inference because the samples then
fail independence.

**Finite errors.** Write H for the sum of the first three two-sample
inputs. The exact computation gives H ≥ m(I−P) with
m = (9/64)(1−1/√2). Suppose the three probabilities are each at
most ε and the fourth is at least 9/64 − δ. Set a = tr(EP) and
b = tr(E(I−P)). Then mb ≤ 3ε. The fourth input has largest eigenvalue
9/64, so a + b ≥ 1 − 64δ/9. Since E² ≤ E, the squared Frobenius
distance satisfies

    ‖E−P‖² ≤ 1 − a + b ≤ 64δ/9 + 6ε/m.

[Lean](Detector.lean) checks the scalar bound and rescaling. The
matrix hypotheses are checked separately. The square root of this
bound controls the absolute probability error on each normalized
input. A fixed error of that size can dominate a small quadratic
increment. It does not give a curvature error bound in the limit.

## Replay

Release `20261203-electric-seams-v1`. The program replays the parent
and checks the two Level 202 manifests, including radius 7,904 SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The enrolled contacts come from the surveys. The additional visits
are follow-ups. From the research root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/vacuum/detector
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.vacuum.detector
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Detector.lean")
~~~

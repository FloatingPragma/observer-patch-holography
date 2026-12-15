# Which changes increase every recorded odd rate?

**One fixed field gives a single cone. Two unknown fields can give two distinct cones.** A comparison can increase every tested odd rate through six writes yet lower a particular one at eight. The theorem concerns a family of probabilities across launches. It gives no temporal ordering of their events.

[Joint frequencies](history_cone.json) · [Simulation](history_cone.py) · [Exact history and numerical checks](test_history_cone.py) · [Independent pair detector](pair_chart.py)

## 2a · What each home reports

Use the [six homes and launch slots](return_gain.md) of Level 202 group 4077605815, release `20261203-electric-seams-v1`, radius 13952. The receipt lists their offsets and manifest digest. These are simulated follow-ups. Each sweep takes two continuing writes, including waits. Keep its six lower flags, preserving coherence inside each answer. On fresh copies choose the terminal sweep in advance. Count a success only for a particular complete mask history h ending back at mask 50 and an odd 02 exchange there. Count all launches. **Continue through earlier returns** with flags alone. No earlier sign or vacancy measurement enters.

Compare preparations by requiring the probability of each such success to be nondecreasing. Including the complementary outcomes in that requirement would force equality. Use [the two difference modes](../row_26/response_ranges.md) on the launch slots, with block K=(mI+r·σ)/2. The uniform slot has zero odd probability. Each history acts on the slots by a scalar times a unitary. Indeed the tree counts fix all lower transfers and neutral encounters then enact their usual turns. Thus

    j_h(f) = p_h(f) tr(P_h K),        P_h = (I+n_h·σ)/2.

Here p is the history probability. Pulling back the final sign gives the same projector in both fields. Uniform-slot coherences drop out. The comparison orders the detectable blocks, allowing ties of distinct preparations.

## Why two histories suffice as generators

Use [these two returns](../row_26/return_frame.md) as letters, in chronological order. With T=(I+i Swap)/(1+i), a=(50) acts by T₀₂, and b=(13,50) by T₂₃ T₀₂. Both can follow either letter. Ignoring scalar phases on the two modes, each T is exp(iπ Swap/4). The two traceless swap axes have dot product −1/2 since their product is a three-cycle of trace −1 on the modes. The rotation of b has cos(θ/2)=3/4. A rational θ/π would make 2cos(θ/2)=3/2 the sum of a root of unity and its inverse, impossible for a noninteger rational algebraic integer.

Positive powers of b therefore approach every angle about its axis. Also a⁴=I and a is a quarter-turn. The axis of b is distinct from that of a since b changes the 02 projector. Conjugation by a gives a second nonparallel rotation axis. These two circles generate SO(3). Indeed conjugating one axis around the other by a quarter-turn supplies a third linearly independent direction. The product map of three rotations then contains a neighbourhood of the identity by its full-rank derivative, and SO(3) is connected. Consequently the **closure** of the accessible projectors is the full sphere. Since all word probabilities are positive,

    every j_h nondecreasing  ⇔  ΔK positive semidefinite  ⇔  Δm ≥ |Δr|.

Necessity follows by testing the dense axes. Sufficiency covers every returning history, including those outside the two-letter family. No bounded list of the raw inequalities gives this round cone.

## A hidden field held fixed throughout each launch

The three B turns each exchange a lower with probability x=(π sin w/(4w))², w²=(π/4)²+[(9+6f)/216]² on the launch or the fully crossed pattern. The exchange changes the edge reading from −f to −f−3 or back. Thus p_a=(1−x)³ and p_b=x⁶. The ordering is strict since sin(w)/w decreases for 0<w<π.

| f | p_a | p_b |
|---|---:|---:|
| 0 | .12522658 | .01556847 |
| −1 | .12502517 | .01561871 |

For a classical mixture let K_f **include** its prior weight. The observed j_h is the sum of the two weighted terms. Prepend 4n copies of a to any test word and divide the inequality by the field-0 prefix probability. Its projector is unchanged and the other field's coefficient tends to zero. For field −1 prepend powers of b along an unbounded subsequence tending to identity in the rotation group. The same limit isolates that field. Therefore the full comparison requires and suffices that **each ΔK_f be positive semidefinite**. If the two blocks always factor with fixed priors and a common neutral input, this reduces to the single cone.

This limit assumes arbitrarily long records on the same release protocol. Even a tenfold field likelihood ratio for either pure-letter prefix costs more than 1290 decimal orders of probability here. Finite tomography such as the [pair comparison](pair_chart.py) can instead predict the order from the inferred blocks with calibration and error bounds.

## Two finite checks

* **Known field.** Set v=(−3√3,−√3,1). Change (m,r) from (1/2,−v/16) to (5/8,v/16), filling the remaining weight with the uniform slot. Enumerating the [exact neutral turns](test_return_axes.py) gives n·v≥1 on all 1, 8 and 82 returning histories at sweeps one, two and three. Every joint increase exceeds .0000152 in both fields. For **aab** at sweep four n·v=−5. The two rates are 13p_a²p_b/32 and 5p_a²p_b/32, approximately .00009918 and .00003815. The drop exceeds .000061.
* **Hidden field.** Use equal priors and r=0 in both. Change the conditional m values in field order (0,−1) from (0,1023/1024) to (1,0). The aggregate Δm=1/2048 is strictly positive with Δr=0. Yet the raw a rate rises from .03122577 to .03130664 while b falls from .00390086 to .00389212.

Both checks tolerate absolute errors of .000004 per raw joint probability since each difference costs twice that. This is a required precision, including preparation. Neither the archived lifetime nor a finite number of trials is assumed to attain it. These tests establish a response order under specified detectors. They leave the relation to elapsed proper time, common events and physical geometry open.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -W error -m "$m.history_cone"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_history_cone" "$m.test_return_axes"
~~~

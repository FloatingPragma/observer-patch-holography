# A smooth delay without a change of path

**A single fixed display can shift every deadline frequency just as a small extra delay would, to first order.** Its clock starts after receipt of the input. This is an alternative explanation to control for when interpreting a smooth timing shift. It supplies no evidence of a change in flight time.

[Prediction](smooth_tag.json) · [Calculation](smooth_tag.py) · [Direct product checks](test_smooth_tag.py) · [Sharp return obstruction](deadline_floor.md)

## 2a · What is reported

Use the [signed pulse](mark_echo.md) of width 1/80 at sweep 360, N=960 sweeps per preparation unit. Take K equal-weight E,D pairs with one common hidden fair sign. The weight on each pair uses the same calibrated packet mode, with squared norm b=.14487294 before normalization. Supply coherent collection at D1545 and compensate all transport phases before starting the display. Receipt of the entire code is the trigger independent of its contents. The participants can compare D1545's fraction of tags displayed by local deadline y on fresh trials, counting all misses. Integer deadlines require only a timer that rounds the delay up to the next display interval. No propagation, collection time or conversion between display intervals and guide writes is inferred.

Fix the electronics before varying pulse strength t. The blank delay is Gamma with shape 4 and scale σ=2 display intervals. For y>0 put

    x=y/σ,    f(y)=exp(−x)x³/(6σ),    h(y)=√2(1−3/x).

Use zero density at earlier times. On the blank |0⟩ and the normalized equal sum |2⟩ over two occupied pairs, use the effect density

    f(y) [[1, −ν h(y)], [−ν h(y), h(y)²]],    ν=1/2.

Occupancy here means a whole normalized packet on one pair. Use f times identity everywhere else, including every input for K=1. The determinant is nonnegative for |ν|≤1. The block integrates to identity since h has mean zero and variance one under f. Integrated deadline effects are therefore probabilities on every input. The blank calibrates σ. Separate supplied (|0⟩±|2⟩)/√2 references with fixed phase calibrate the sign and gain through the difference of deadline frequencies, 2ν√2 σ f(y). Neither the detector nor the trigger uses t or the hidden sign. These collective projections and references are supplied apparatus.

## 2a · Why it imitates a time shift

In the [actual product](mark_limit.md#the-actual-collective-launch), each local packet amplitude relative to blank is ∓i√(tb/K). Thus the joint blank probability is c=(1+tb/K)⁻ᴷ and the relative amplitude on |2⟩ is −a with a=tb√[(1−1/K)/2] for **either** sign. The exact density on one copy is

    f(y) [1+c(2ν a h(y)+a²(h(y)²−1))].

Since fh=−√2 σ f′, every deadline probability has right derivative −d f(y), the derivative of the blank cumulative distribution at y−td, with

    d=2νσ b√(1−1/K).

For K=2,5 and N⁴ the delay slopes are .2048813, .2591566 and .2897459 display intervals per unit t. The last uses the exact finite formula. For K=5 at deadline 6, the blank probability is .3527681. At t=1 the predicted rate is .3308619, or .3811966 with reversed phase. Absolute errors below .01 per rate separate these predictions. Independent fair signs per pair erase the linear term. The clock shift is only a first-order fit. At deadline 1 and K=5 the derivative is negative but the unit-load probability exceeds the blank.

Near the front the blank rate is of order y⁴ and the slope of order y³. Thus the sharp-edge contradiction does not apply. The delay law can be tested and reversed by changing only the electronics. Identifying a common light path would require an independent calibration of its response during the same source change.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.smooth_tag` from the repository root.

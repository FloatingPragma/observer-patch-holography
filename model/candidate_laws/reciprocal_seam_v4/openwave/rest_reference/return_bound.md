# One charge return rules out an additive work balance

**Holder 10 records a return probability of .167655. If the loss of free kinetic price paid exactly the rise in the two-count electric price, that probability would be at least .18.** The inference uses the calibrated free dispersion and second sweep. It needs no phase detector during the trial.

[Receipt](return_bound.json) · [Calculation](return_bound.py) · [Independent interval check](test_return_bound.py) · [Cycle prices](cycle.md)

Use the [seven-holder guide](force.md#which-observers-and-which-impulse) from Level 1 release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are simulated follow-ups on the archived wiring. Put the lower at holder 10, site 6. Set u = −1, so all forward cuts start at +1. Keep the balancing exterior and close the circulation as in the guide. On fresh trials record whether the lower is back at 10 after **four local counts**, two sweeps. Take no intermediate reading.

## Why the second sweep tests the first

Holder 10 waits on the first count and meets only holder 36 on the second. Hence after one sweep only sites 5 and 6 can report the lower. Allow any mixture or coherent combination on those alternatives. Let M be the biased sweep. Put a = M₆₅, b = M₆₆. On this pair the effect for the later return is L = (a,b)†(a,b). Its mean is the measured probability P.

Use the balanced sweep angles on [0,π) as the free kinetic price K. Identify the two settings by adding the same circulation to every location alternative with a common phase convention. A displacement from site 6 to 5 increases the electric price by 4/27 over two counts. Thus the change in the proposed sum from the sharp launch to the end of sweep one is the mean of

    D = K restricted to {5,6} − K₆₆ I + diag(4/27,0).

The [interval test](test_return_bound.py) gives a first diagonal above .93 and determinant above .012 for D + (5/2)L − (9/20)I. This two by two Hermitian matrix is positive. Therefore

    kinetic change + electric change ≥ .45 − 2.5 P.

It follows that balance requires P ≥ .18. Direct propagation encloses P between .16765469 and .16765470. The bound exceeds .03086 radians per sweep. Even allowing .01 absolute error in P leaves more than .0058. Calibration errors in D and L reduce the bound by at most ‖δD‖ + 2.5‖δL‖. The stated margin assumes the calibrated continuation, matched phases and exact support.

The check builds each layer from two-site rotations and waits. For the [free angles](../threshold_readout/extent.md#where-the-first-line-comes-from) θⱼ = π/2 − 2 asin(cos(πj/7)/√2), j = 0,…,6, write zⱼ = exp(−iθⱼ). The roots are distinct. Applying the projector ∏ₖ≠ⱼ (M₀−zₖI)/(zⱼ−zₖ) of the balanced sweep M₀ to the two endpoint inputs and weighting by θⱼ encloses the required block of K.

## Controls and scope

Parking at 10 through sweep one gives zero change and P = .500239. Marking the location after sweep one preserves both position probabilities there but gives P = .375179. Neither trips the inequality. In the unmarked calculation the free price drops .032477 while the electric price rises .074039. Their difference exceeds the lower bound.

This excludes the specified additive price on this release. A field-dependent kinetic term, work exchanged on switching, or another choice of energy can change the prediction. The test determines no absolute energy per stock.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$m.return_bound"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_return_bound"
~~~

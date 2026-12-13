# Predicting a charge report with an unknown field zero

**Two equally spaced settings predict the next pair of charge probabilities without knowing the absolute field reference or a constant destination cost.** Identifying a new price above a threshold needs more information. Two preparations that agree perfectly under the registered law can differ on whether this detector ever reaches that threshold.

[Six-word replay](offset.py) · [Probabilities](offset.json) · [Independent interval calculation](offset_test.py)

## The comparison

Use the [isolated experiment](intrinsic.md) on fresh copies of the first [source triple](long_13952.json). A, H and B are 1442341204, 1442341236 and 1442341207 respectively. The receipt records the source file digest and manifest SHA-256 for release `20261203-electric-seams-v1`, seed 2026120202. The archive identifies the preparation. All probabilities below are calculated follow-ups.

Stage the A–B then A–H exchanges with their electric writes. H holds the vacancy. For each setting let B report a negative charge after one aligned A–B count. Record its probability p from the sharp Y opening and q from the equal coherent opening. The latter has a fixed relative minus sign in v4. A supplied plus sign tests sensitivity to a reversed phase reference. No intermediate record distinguishes the coherent alternatives. Balance the exterior separately for each preparation and keep it fixed during that trial.

Index the settings by j = −1, 0, +1. Suppose the exchange g is positive and constant and the diagonal price difference D for moving the lower from A to B is affine in j. This follows for an equally stepped field f and the registered price, since D = ((f+3)²−f²)/108. A constant destination bias also preserves affinity. For a fixed real opening sign σ, +1 for the registered opening and −1 for the phase control, the isolated rotation gives

    r(j) = (q(j)−1/2)/p(j) = σ D(j)/(2g)
    u(j) = √(1+r(j)²)
    p(j) = sin²(g u(j))/u(j)².

Use positive sharp probabilities and the short branch 0 < g u(0) < π/2. The four calibration reports at −1 and 0 suffice to calculate

    g = asin(u(0) √p(0))/u(0)
    r(+1) = 2r(0)−r(−1).

This fixes p(+1) and q(+1) = 1/2 + r(+1) p(+1). The forecast uses neither σ nor a numerical field scale. It requires the same opening phase at every setting. A changing phase or an arbitrary complex phase falls outside this calculation.

## When the detector can tell prices apart

The first two rows use v4 with different supplied field references. The last two change one element of the apparatus or preparation. The bias adds −1/18 only while the lower is at B during release. The rival column additionally charges max(0, |E|−3)²/18 per link, which vanishes on all calibration trials.

| Preparation | Predicted and replayed p(+1) | Predicted and replayed q(+1) | Rival q(+1) |
|---|---:|---:|---:|
| f = j | .49916168 | .54413558 | .56169032 |
| f = j−1 | .49969808 | .52650981 | .52650981 |
| f = j with bias | .49969808 | .52650981 | .54413558 |
| f = j with reversed opening sign | .49916168 | .45586442 | .43830968 |

The middle rows coincide for every j under the quadratic rule because lowering f by one reduces D by 6/108. Their held transfer reaches +3 and +4 respectively. Consequently **agreement with the quadratic prediction can coexist with the rival price** if the absolute reference is unknown. A separate reading of the actual link field can distinguish these preparations.

With independent absolute error allowances of .0001 on each calibration probability, interval arithmetic bounds the forecast error below .00025 for p and .0005 for q in these four examples. Allowing another .0001 on the held detector, the discrepancy in q exceeds .016 wherever the surcharge is active. These are conditional resolution bounds. No sample precision is inferred from the archive.

For [row 23](../row_23/README.md) this checks response to applied settings. The measured steps supply no physical momentum scale or onset of running. For [row 14](../row_14/README.md) this displacement bias depends on the destination. A price depending only on total stock still contributes the same phase to both alternatives.

From the research repository run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.slice202
.venv/bin/python -B -W error -m "$m.offset"
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/slice202/offset_test.py
~~~

# Can a local intervention change the interior sign?

**Yes, on the finite guides.** A phase at one holder halfway through the wait changes the [timelike comparison](two_tails.md) while the endpoint clicks stay fixed. The same operation beyond the reach of the launch gives zero. This tests sensitivity of the signed detector. The [metric variation](inside_metric.md) requires a separate identification.

[Raw sign probabilities](inside_sign.json) · [Replay](inside_sign.py) · [Checks](test_inside_sign.py)

## 2a · One phase at one counted event

Use the [two independent colour guides](../row_28/guide_current.md), each of 104 holders with taps 50…53, and the two independent field-0 triggers of [the original experiment](two_tails.md) at m=15/32 and 17/32. At group 4077605815's fifth continuing write, homes 1359201950 and 1359201945 report joint neutral and odd. Their click rates are .025019 and .028355. The [receipt](inside_sign.json) pins the Level 202 radius 13,952 manifest. The archive gives the trigger contacts. The coherent launches, paths, local phase, delays and common sign axes are supplied follow-ups.

For N=64,128,256 sweeps per chosen delay unit, wait n=N/16 sweeps. Each sweep takes two continuing records. At write n, after the B layer, holder E50 applies phase exp(iα) to colour 2 alone. Nothing is read there. At write 2n each tap measures X or Y on fresh copies. Subtract the results for opposite E launches, equivalently use twice the imaginary part h of the product of the two weighted complex returns. Keep misses as zeros. The two triggers multiply h by L=2N² times their joint rate divided by the fixed reference determinant. Write Z=Lh. Compare fresh launches at α=±.01 radians.

| Sweeps n | Signed slope [Z(+.01)−Z(−.01)] / [2 sin(.01)] | Slope divided by 2L Re Wₙ at zero phase |
|---:|---:|---:|
| 4 | −16.82939 | .16667 |
| 8 | −11.83317 | .12857 |
| 16 | −8.43455 | .09518 |

A common gain cancels in the last column. A phase applied to the whole outgoing E mark would instead give one at every lag. E51 gives the same slope as E50. Opposite phases applied together at E50 and E51 give an even response with **zero signed slope**. E33 is at least 17 links from the E launch, beyond all three midpoint fronts, and gives zero in each arm.

## Why the finite signal is nonzero

Put n=4j, Cₖ=binom(2k,k)/4ᵏ and a=(1−i)/2. The E pilot is even about the bond 50–51. Reflection preserves both layers in the tested cone. Its launch-to-50 and 50-to-return amplitudes at half time are therefore both A₂ⱼ/√2, where A₂ⱼ=a Cⱼ. The latter statement uses reflection on the row of the propagator. It does not reverse time. A phase changes the ordered product by

    Wₙ(α)−Wₙ(0) = (exp(iα)−1) A₂ⱼ² B₄ⱼ/2,
    B₄ⱼ = −(1+i) C₂ⱼ/[2(4j−1)].

The coefficients follow from the [two unperturbed returns](../row_28/guide_current.md). The signed quotient thus gives the exact derivative −L Cⱼ² C₂ⱼ/[4(n−1)]. The replay uses the full registered one-mark sector independently of these coefficients. In the receipt the E pilot sign probabilities are indexed by phase, tap and X/Y. D needs one common tape.

At exact phase and reference calibration, absolute errors of 5×10⁻¹⁰ per sign probability and 10⁻⁷ per trigger rate suffice for less than .00045 error in Z and .046 in its signed quotient. The [test](test_inside_sign.py) uses both pilot norms and bounds both trigger errors. These are resolution requirements.

## 2b · Limit of the comparison

For paths long enough to avoid the ends, Cⱼ scales as j⁻¹ᐟ². At fixed delay, L grows as n² and the slope from this one phase decays as n⁻¹ᐟ². A midpoint on the colour guide identifies a holder and its write. It supplies neither a point on a reconstructed null sphere nor a calibrated curvature perturbation. The inserted phase can exchange work with its controller. A continuum metric test would need independent identification of the perturbation, its support and its strength under refinement.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.inside_sign"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_inside_sign"
~~~

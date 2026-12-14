# A held calibration test at 481

**The three signal gains fail as direct measures of relative proper area and volume with the proposed energy source.** At fixed signal volume the central energy and the inferred curvature both increase. On a second preparation the energy increases at every holder while the inferred curvature decreases. Even independent positive rescalings of area and volume fail on the two larger regions.

[Measured contrasts](gain_stress.json) · [Calculation](gain_stress.py) · [Checks](test_gain_stress.py) · [Fixed-volume family](three_gains.md)

## 2a · Independent readings, one reference

Keep the same Level 4 guide 291–290–481–483–480, fixed exterior, A first and correlated reference. The receipt pins the release and previous measurements. These are simulated follow-ups. For **geometry candidates** take forward tag matches at count two and reverse matches at three on separate copies, as in [three gains](three_gains.md). For **matter** use fresh copies without replacements. Resolve the [eight local sign settings](regional.md) at the two origins, reflecting the order after A. Retain all channels. An isolated analyser turn uses the specified triple. The test cross-checks against the outer and inner active repeats at 290 and 483. No transmission gain enters these local readings.

A prime denotes a derivative of the comparison at the reference. For a preparation name it is the derivative per unit unreported admixture. For differences subtract two such derivatives. Use only stationary preparations, with energy E and longitudinal pressure S at 481 in the [same units](stress_balance.md). Writing o,i for the two odd rates, the [stationary calculation](stationary_pair.md) gives E=o+2i, S=o and zero flux. The forward area A and reverse volume V therefore satisfy

    A′ = −3(E′+S′)/4,        V′ = −3(E′+3S′)/4,
    Σ = 2V′/3 − A′ = (E′−3S′)/4.

These identities involve one longitudinal pressure. A conversion to three equal spatial pressures would be an extra premise.

| Change | E′ | S′ | A′ | V′ | Σ | Rest moments at 1,2,3 |
|---|---:|---:|---:|---:|---:|---|
| Fixed V, per d=a−1 | 4 | −4/3 | −2 | 0 | 2 | 24, 96, 56 |
| ψ | 2/3 | 0 | −1/2 | −1/2 | 1/6 | 4, 28, 68 |
| Random odd pair H | 1/5 | 1/15 | −1/5 | −3/10 | 0 | 1.2, 12, 38 |
| X less H | 1/5 | 1/5 | −3/10 | −3/5 | −1/10 | 1.2, 19.2, 73.2 |
| Y less H | 2/5 | 0 | −3/10 | −3/10 | 1/10 | 2.4, 16.8, 40.8 |

The first row is twelve times the ψ slope plus four times that toward 11111, by differentiating the actual mixture. The [X,Y controls](score_clock.md) use the same release. The last column is independently computed from the [three proposed radial weights](../row_27/equal_shells.md), including the radius factor.

**Shell check.** The first row has energy increments (−8/3,0,4,0,−8/3) and sweep-mean pressure −4/3 throughout. Total energy decreases by 4/3. The two weighted mass means inferred from the moments are 48 and −16. This is a signed redistribution. The [equal-shell sign argument](shell_signs.md) for ψ alone, whose means are both 16, cannot be transferred to this direction.

## 2b · Which interpretation fails?

Test the following joint identification on every comparison at one chosen reference radius L. Take A and V as the relative proper area and volume of a smooth ball with a Euclidean reference slice. Allow the boundary to move. The [shape variation](three_gains.md#2b--what-geometry-would-have-to-change) gives

    L² times the kernel mean of the spatial scalar curvature derivative = 30 Σ.

Compare with the [finite Einstein chain](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1099-L1131). On a common rest slice with zero reference extrinsic curvature, the extrinsic terms in the Hamiltonian constraint have zero first variation. At fixed Λ and positive gravitational coupling a common conversion of material energy must then give a **positive constant times** the energy variation. For a centre reading this needs small-ball control of the kernel mean. For a finite region one can instead test the same weighted integral of a calibrated density. Assume the chosen rest moment gives that integral with fixed positive gain and no unmeasured controller or exterior contribution. Changing the surveyed boundary is accounted for by Σ. The application beyond the fixed-V curve requires both surveys to retain their physical calibrations there.

* **Calibrate once on ψ.** The curve requires twelve times its curvature response, against six times its central energy. The ratios of the three candidate rest moments are 6, 24/7 and 14/17. None reaches twelve. No second scale was inferred from the curve.
* **No calibration needed for the sign.** For X less H the energy increments are (.4,.4,.2,.4,.4), with sweep-mean pressure .2 and zero flux. Every nonzero nonnegative sum of these rest energies is positive, while Σ=−.1. Any claimed identification must account for a discrepancy greater than .1 in Σ units, including all physical remainders.

## What if the volume scale is unknown?

Allow separate derivatives α,β>0 converting A,V to relative proper area and volume. The geometric combination becomes

    Σphysical = (3α/4 − β/2) E′ + (3α/4 − 3β/2) S′.

**One exact escape at the centre** is β=α/2, forced if this combination must be proportional to E′ on both independent directions. It gives αE′/2. Thus the opposite sign above tests the direct fractional convention. The material and signal data alone cannot justify halving the volume response. Staying only on V′=0 would hide that freedom.

**For the larger regions compare X directly to Y.** Their area slopes agree. The volume difference is −.3, hence Σphysical=−.2β. The rest differences are **+2.4 and +32.4** at the two larger radii. This excludes the identification there for all positive gains, even allowing the volume conversion also to depend smoothly on A. It leaves a dependence of physical area on other records, different source profiles and other instruments open.

With absolute error ε per tag or blank match probability, each gain costs at most 12ε. A difference of two slopes costs at most 96ε in Σ for the direct convention. With error ε per local odd probability an energy difference costs at most 6ε per site, giving at most 360ε on the second moment. At ε=.0001 both signs in the underlying tests are resolved with exact reference calibration and settings. Unknown conversion gains and physical errors require their own bounds. These controlled comparisons do not disprove a gravity law or establish a physical spatial survey.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.gain_stress"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_gain_stress"
~~~

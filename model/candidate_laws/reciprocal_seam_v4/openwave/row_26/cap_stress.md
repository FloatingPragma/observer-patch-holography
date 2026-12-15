# Can two static caps tell the observers which energy they measured?

**Yes, conditionally.** If the regional generator has the geometric conformal normalization, two enclosing caps separate the integrated local energy from the energy that generates the central observer's static time. The horizon size drops out. On the two Level 3 field trials, identifying either total with the equal free energies rules out confining both sources to the smaller cap. One comparison of rim clocks would sharply restrict how much of the second source can be inside it.

[Calculation](cap_stress.py) · [Limits](cap_stress.json) · [Sharp controls](test_cap_stress.py) · [Measured slopes](compact_action.md) · [Finite shell inequality](shell.md)

## 2a · Inputs at one clock event

Use observer 0's Level 3 chart from `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. These are [prepared field follow-ups](flux_pair.md) with matter held. At launch, X displaces the centred flux on faces 40,41 via 84–87. Y instead displaces 33,49 via 121–126. Each uses an unread fair sign and one unit of excess [free energy](crossing_action.md). On separate copies the receiving groups compare the joint potential-difference and centred-flux entropy derivative per unit admission probability at the common c5 reference. Observer 124 can check the impulse moments two counts later. The comparison uses the launch slopes.

| Register around face 40 | X | Y |
|---|---:|---:|
| 12 faces | 3.895357 | 2.995948 |
| 13 faces | 6.142863 | 2.998750 |

Allow .004110 nats per entry, including the [.000110 numerical allowance](compact_action.md#check-the-nearly-pure-oscillators). The remainder is a tolerance for the proposed identification. No proper rim or clock rate is recorded for these apertures. The chart angles do not set either of them.

## 2b · Recover two different integrals

Assume concentric balls at the same event on the central rest slice of a static de Sitter reference. Set c=ℏ=1. A rim at proper radial distance Lα, 0<α<π/2, has areal radius a=L sin α and lapse n=cos α relative to the central clock. For a contribution at angle χ put N=cos χ and dE=δTᵤᵤ dV in the local normal frame. Compare E=∫dE and K=∫N dE. K weights the same material by the static time generator. This comparison by itself says nothing about flux conservation.

**Extra hypothesis for finite caps.** Require the regional modular generator to act with the geometric conformal weight and with the same calibrated stress throughout. In conformal coordinates the metric is L² sec²η times the unit time cylinder over the three-sphere. The radial diamond field is

    ξ = [(cos η cos χ − cos α) ∂η − sin η sin χ ∂χ] / sin α.

Its null components are (cos(η±χ)−cos α)/sin α, vanishing on the corresponding null faces. Its inward normal lapse gradient at the rim is one. With the geometric 2π normalization the first variation at η=0 is therefore

    S(a) = (2π L²/a) ∫ (N−n)₊ dE.

At a hemisphere this reduces to 2π L K. For small proper radii it gives the [leading flat kernel](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L5334-L5364). The OPH [G2 premise](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L269-L286) concerns that leading physical contraction. A static metric alone gives no exact finite modular action on these detector registers.

For a second rim b>a of lapse m<n, both enclosing the changed source, define D=(n+m)/[2π(b²−a²)]. Since b²−a²=L²(n²−m²), even a signed variation gives

    E = D [b S(b) − a S(a)],
    K = D [n b S(b) − m a S(a)].

Thus independently surveyed radii and relative clock rates suffice. In flat space n=m=1 these two answers coincide. At fixed geometry the two error bounds for absolute slope errors εₐ,εᵦ are D(bεᵦ+aεₐ) and D(nbεᵦ+maεₐ). Close rims amplify errors. A third enclosing cap must return the same two answers on the next pair. The [test](test_cap_stress.py) gives a signed example and a shell missed by the first two readings.

For a nonnegative excess extending beyond a, these expressions instead bound the corresponding energies inside a from above and those inside b from below. A point between rims contributes fractions (N−m)/(n−m) of its proper weight and n(N−m)/[N(n−m)] of its static weight. Both lie in [0,1]. Thus the two versions of the [shell comparison](shell.md) apply separately.

## Test the measured impulses without fitting a radius

Write h=a/b, q=m/n. The ratio of the two inferred Y to X values is

    F(k) = [Y₁₃ − k Y₁₂] / [X₁₃ − k X₁₂],
    k=h for E,     k=hq for K.

The denominator stays positive. Even the largest allowed numerator and smallest denominator give a strictly decreasing ratio for 0≤k≤1. Hence a compact source with equal positive totals fails in **both** conventions. This part allows signed changes. A common multiplicative gain cancels.

For nonnegative excess let u=tan(α/2) at the inner rim and v the same coordinate at the outer rim. The kernel for each point, divided by the rim's half-angle tangent, is nondecreasing with aperture. Indeed, writing w=tan(χ/2), it is proportional to (1−w²/u²)₊/(1+w²). Thus

    h ≥ u/v ≥ k₀ = (2.995948−.004110)/(2.998750+.004110) > .996329,
    atanh(n) − atanh(m) ≤ −log k₀ < .003678.

This is a clock test even without a source energy calibration. For equal total **proper** energies, less than .977% of Y can lie inside the 12-face ball, since Eᵧ(inside)/Eₓ(total) ≤ F(h) ≤ F(k₀) with the adverse errors. This extends the [flat bound](../row_19/shell_reversal.md#could-the-second-impulse-be-localized-inside-the-12-face-region). For equal total **static** energies the analogous fraction is below 49% by F(0). A near-horizon shell can make q small despite the small absolute lapse difference.

**One extra clock comparison.** If the outer to inner rim rate q is at least .99, the latter fraction is below **1.95%**. At fixed q, put e=(1−k₀²)/(1+k₀²). The lapse test requires (1−q)n+qe n²≤e. For q=.99 this gives n<.328451, hence h=√[(1−n²)/(1−q²n²)]>.998798. The minimum hq at fixed q occurs at equality in the lapse test since h decreases with n. Along that equality u=k₀v, increasing v decreases both q and hq=k₀(1−v²)/(1−k₀²v²). Thus the bound from q=.99 applies for every larger q as well.

The static bound at fixed q is sharp for these four intervals alone. At the limiting rims place Y at the centre and X at the centre and the inner rim to give the adverse slope endpoints. Put enough extra Y outside both rims within the patch to equalize K. These supplied positive profiles reproduce the four readings. They make no claim about the other inputs or the [third aperture](compact_action.md).

The needed independent measurement is the ratio of elapsed proper times at the two stationary rims over the same interval of static time, for example between two repeated pulses on fixed paths with stable delays. The [marked-square clocks](../row_28/static_marks.md) do not identify those rims. Nor does the field action establish which total, if either, is its physical stress integral. These tests leave open a different regional register, extra terms or finite-size errors, and the common physical normalization.

## A separate test on the two-sided colour preparation

At Level 4 the [six-holder survey](survey_kernel.md) has an independently checkable **flat** comparison. Use release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. With 288–291–290–481–483–480 numbered 0…5, read the 27 ordered labels on 123 at 290 before B. Keep the same charges, exterior, 186 colour settings and continuing records including waits. Use a reference repeating after B then A, or the [specified stationary averaging](regional_labels.md). Only the reference is required to repeat. The test assumes access to arbitrary normalized perturbations of the individual label frequencies at the chosen stop, as permitted by the survey preparation's uniform reserve. The supplied survey reference gives the exact entropy derivative β₀ times the mean ordered score change, β₀≈1.208833245. On the [passing contrast](moving_source.md) at count one, A next, the score increment is 1/2 and the same preparation with the A ordering gives .60441662 nats per unit change. The test below concerns the **B** calibration for all normalized label changes. A single slope alone would not force a Gibbs histogram.

Ask what would happen on a static cap of **unit areal radius** with the same assignment of π/8 in proper energy per local score unit. Retain the proposed common nonnegative vertical support, zero mean height z, and surveyed limits l≈−.32143828 and u≈.06270777. Require the central energy increment to have this distribution, with other contributions absent or held fixed. Assume the survey lengths are calibrated so that the areal distance from 290 is at most |z|. This includes taking |z| as proper radial length on the round slice. The transfer of the chart to these lengths, the energy unit and the physical support are hypotheses.

Write s=1/L² for the cap fraction. From the conformal kernel the required entropy gain satisfies

    β ≥ (π²/4) E[(1−z²)/(√(1−s z²)+√(1−s))].

For s>0 the integrand equals [√(1−s z²)−√(1−s)]/s. It is concave in z and strictly increasing in s. Its chord on [l,u] therefore gives the minimum at fixed zero mean, attained for the areal placement at the two endpoints with probabilities u/(u−l) and −l/(u−l). The minimum at s=0 is exactly β₀. Any s>0 raises it at fixed calibration.

**Even changing the stationary preparation has a limit.** Requiring the gain times score for all label variations forces the per-label reference weights to be proportional to exp(−β score) by differentiating the entropy on the normalized simplex. The [stationary histogram inequalities](regional_labels.md#why-1220592-and-above-are-impossible) exclude every such reference at β≥1.220592. The minimum above crosses that threshold between s=.037472 and .037473. Thus **s≥.037473 fails**, corresponding to a necessary lapse above .9810846. The [interval check](test_cap_stress.py) uses the surveyed support planes. At s=.04 the best endpoint gain is about 1.221402. Its first histogram inequality misses by more than .000062, resolvable at absolute errors below .00002 on each of the three nontrivial frequencies at exact calibration.

This tests the named apparatus and supplied physical identifications. It sets no limit on the de Sitter scale itself. A change of clock conversion, a different support class, extra terms or a different regional register needs a fresh comparison.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.cap_stress"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_cap_stress"
~~~

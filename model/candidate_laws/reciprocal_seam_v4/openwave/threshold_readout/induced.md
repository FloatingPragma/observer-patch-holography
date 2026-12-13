# Can two separated probes change each other's stationary reading?

**Yes. The change is −.02820403 radians per sweep relative to the mean of four stationary lines.** The two probe loops share no edge. Their direct electric price has zero mixed term. After a charged release the mixed term survives even when the holders use only a sharp preparation and terminal charge reports. At equal input power a predominantly long wave and a predominantly short wave give very different shifts. The result measures an interaction induced by the prepared charged medium. Its absolute action and a universal onset remain open.

[Readings](induced.json) · [Calculation](induced.py) · [Independent intervals](test_induced.py) · [Probe ruler](../probe_scale/README.md) · [First line](README.md) · [Active price](inverse.md)

## What holder 2 measures

Reuse the Level 1 path 2 → 5 → 7 → 4, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3. The archive supplies the enrolled contacts and priorities. Each fresh trial starts with a sharp lower at 2 and three identical colours. The holders align continuing records at release. A sweep consists of the middle comparison followed by the two outer comparisons, two counts including waits. At sweeps 0 through 12 holder 2 asks whether the lower returned. Reserve sweep 24 for a separate check. No one reads the path during flight.

Use the [balanced preparation](README.md) with three integer bypass circulations (1,0,−1), then add a probe u to those circulations. The exterior stays fixed during each release. For a lower at position i = 0,…,3 the internal field on cut j = 1,2,3 reads

    Eⱼ = 2 sᵢⱼ + uⱼ,      sᵢⱼ = +1 if i ≥ j and −1 otherwise.

Transfer the [two-link exchange calibration](branches.md) from panel 01 and the [electric calibration](origin.md) from the known unit decrement on the first Level 202 triple. This assumes the same count unit, exchange, quadratic coefficient and waiting price here. They give g = π/4 and χ = 1/108. The response does not set either. Each visit pays χ(12 + ‖u‖²) plus the location-dependent price dᵢ = 4χ Σⱼ sᵢⱼ uⱼ and the active exchange generators. The first term and any fixed exterior price are common within a trial.

Remove those common phases. Write the remaining sweep multipliers as exp(−iθᵣ) on the branch continued from 0, π/6, π/2, 5π/6. Our comparison uses the mean phase minus the lowest phase,

    C(u) = [Σᵣ (θᵣ − θ₀)] / 4,      C(0) = 3π/8,
    S(u) = [C(u) + C(−u)] / 2 − C(0).

This is a comparison of three frequency differences in the **same** trial before averaging over signs. It needs no phase reference between different exterior settings. Averaging the two signs removes every linear field term.

## How to identify the three differences

The [sharp return calculation](README.md#checking-the-new-line-from-charge-reports) recovers six positive frequencies from thirteen probabilities. Indeed the return amplitude is the sum of four sweep powers weighted by the four return overlaps. Its squared magnitude is a constant and at most six cosines with nonnegative weights. The second differences remove the constant and the six-by-six moment calculation recovers all six distinct cosines here. Zero probe uses the independently checked balanced angles.

To identify the lowest line, interpolate mathematically along t u from t = 0 to 1. This proof requires no fractional probe. For each visit the norm of its logarithmic derivative is bounded by max |dᵢ|. Differentiating the exponential integrates unitary conjugates of the diagonal d over a unit interval. The product of two visits therefore bounds each phase speed by 8χ ‖u‖₁ ≤ 2/9. The initial gaps exceed 4/9, so no branches meet. Their spread stays below π. Any difference moves at most 4/9.

Write the measured frequencies in increasing order. On all eight nonzero settings the first lies below π/3 − 4/9, the third below π/2 − 4/9, and the fourth below 2π/3 − 4/9. Only the initial π/6 line can give the first. The first three must come from π/6 and the two π/3 intervals. The fourth must come from π/2. The sixth always spans the endpoints. Thus the **first, fourth and sixth** give C after adding and dividing by four. The inversion is a model-probability calculation with moment condition numbers up to 2.21 × 10⁸. No shot precision is assumed.

The independent check exponentiates each two-word pair by interval rotations. For sweep U after removing the common term, the sum of unwrapped phases is T = 6g + 2 Σ dᵢ by the determinant and continuity. The function

    exp(i(T/2 + 2x)) det(U − exp(−ix) I)

is real, as seen by factoring each eigenvalue difference into a phase times a sine. A sign change within 10⁻⁹ on either side of T/4 − C(u) verifies a root. The phase bounds exclude every branch except the lowest from these brackets. This checks the inferred result against the generator with exact registered rates. It provides no experimental uncertainty bound.

## Two disjoint inputs

Vary only the first and last bypass by ±1 independently. The [loops](../probe_scale/README.md#a-single-impulse-contains-all-three-waves) share no undirected edge, including outside the guide. No sum of prices local to individual edges can produce a direct mixed term on a fixed word. On the lowest stationary line **relative to its mean reference**, the four settings give

    J = (−C₊₊ − C₋₋) − (−C₊₋ − C₋₊)
      = 2 [S(1,0,−1) − S(1,0,1)] = −.02820403.

With the stated angle branches, any reference or source term separable into independent left and right prices cancels. This also cancels the registered exterior contribution and the trace contribution, since T is affine in the inputs. A model of independent stationary shifts from these two probes would give zero. The [unchanged local coefficient](inverse.md) is consistent with a nonzero J. The line follows motion on the whole guide.

## Scale and a held return

The neutral comparison independently fixes the link waves at π/4, π/2 and 3π/4 per link. The table gives the fractions of squared probe amplitude in those waves. The last two probes have equal norm and identical absolute inputs on every link. They are integer mixtures, with the small unwanted fraction retained. The middle loop shares exterior edges with its neighbours, so only **internal** action ratios are given. The relative frequency measurement cancels all fixed exterior phases.

| u | Long, middle, short fractions | S, radians per sweep | Internal ratio | Return at sweep 24 for +u |
|---|---|---:|---:|---:|
| (1,0,1) | .5, 0, .5 | .01740069 | .530181 | .92092 |
| (1,0,−1) | 0, 1, 0 | .00329867 | .910936 | .54696 |
| (1,1,1) | .971405, 0, .028595 | .04678645 | .157844 | .47833 |
| (1,−1,1) | .028595, 0, .971405 | .00320556 | .942300 | .99577 |

Under the registered trace convention the average change in the lowest **internal** phase over opposite settings is 2χ ‖u‖² − S(u). Divide by 2χ ‖u‖² to get the internal ratio. The spectral mean contributes exactly the denominator because T's linear term cancels. This is the finite response of a stationary branch after allowing charge rearrangement. It uses no arbitrary dwell distribution or selection on successful transfers.

The calibrated four-word sweep predicts the last column without using the local returns. Independently, the six measured cosines and their weights from the first thirteen stops predict the same held returns within 10⁻⁷ for all eight signs and patterns. An absolute return-probability error of .1 would still distinguish the two last positive inputs against their model predictions. Recovering the spectrum is much more demanding. The balanced control has return one at sweep 24.

## Is the first charged transition responsible?

The [balanced sharp return](README.md#why-this-is-the-first-line-on-the-guide) locates the first transition at π/6 per sweep independently of these shifts. At the release boundary form the Hermitian phase operator with eigenvectors of U and eigenvalues θᵣ − T/4. Restrict its Rayleigh quotient to vectors perpendicular to the **unperturbed** π/6 mode. Retain the original trace reference. This is an analytic diagnostic of which vectors can attain the minimum, with no proposed change to the law.

* For (1,0,−1) reflection commutes with each visit, including the field diagonal. The lowest eigenvector stays even by continuity and the π/6 vector is odd. Excluding that vector cannot change the minimum.
* For (1,0,1) the same restriction lowers S from .01740069 to .00053361. The restricted mixed difference is +.00553013. Reaching the original negative value therefore requires access to that first direction in this representation.

The test links this specific interaction to the first charged transition of a supplied four-word medium. It does not show that the transition is a rest energy, identify the lightest charged excitation of v4, or give an onset determined by that excitation across preparations. Changing the release boundary can change the compressed subspace comparison.

## An exact limit on an absolute coupling claim

All within-setting reports admit an arbitrary common phase a(u) per sweep. This includes coherent launches and adaptive comparisons within one setting at matched counts, since a scalar cancels in every conditioned probability. Adding a(u) = C(u) − C(0) leaves the entire relative spectrum unchanged and cancels the lowest phase shift relative to the registered mean-price prediction. The independent test repeats the charge readings with this scalar. Such an offset can itself have a mixed term. It lies outside the registered additive price and illustrates what these reports alone cannot exclude. The [two-arm check](arms.md) distinguishes this offset during release under explicit assumptions on coherent access to the exterior records and the parked reference.

Thus [OW-23](../row_23/README.md) gains a finite relative interaction and a check on what contributes to it. A universal scale-dependent coupling with an independently predicted physical onset remains open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$m.induced"
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_induced"
~~~

Add `--mounted` to the first command for the original Level 1 wiring check.

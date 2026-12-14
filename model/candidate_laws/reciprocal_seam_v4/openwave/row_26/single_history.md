# What can observer 481 learn alone?

**Nine delayed colour comparisons identify all ten stationary weights in the tested family.** One holder can predict three regional modular readings, the active price and a [whole-register entropy derivative](history_entropy.md). At a single stop its colour frequencies are all one third. The useful information is in comparisons with its own earlier result.

[Replay](single_history.py) · [Rational coefficients and rates](single_history.json) · [Tests](test_single_history.py) · [A difference hidden from every triple](history_control.md)

## 2a · Local history and held measurements

Use the [four registered Level 4 bridges](shared_relays.md) on 291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulations with prepared loads on archived contacts. Keep all four exchanges live. On each fresh trial 481 reads its colour at release and again after n continuing records, including waits, in the same basis. Retain all three initial outcomes and all mismatches. Call the match frequency Rₙ. Count zero gives the normalization R₀=1. The first reading acts on the trial.

Restrict the undisturbed preparation to the span of [common two-colour planes](overlap_reference.md), invariant under common colour rotations and stationary after each two-visit sweep F=BA. Write x for the odd probability on links 1 and 4, y for that on 2 and 3. The [stationary identities](live_source.md) let us check these predictions on separate copies. The price change per count is π Δ(x+y)/2 and the three branch scores are (4x+3y, x+6y, 4x+3y)/7.

| Preparation | R₁ | R₆ | R₉ | Inferred x | Inferred y |
|---|---:|---:|---:|---:|---:|
| Reference | .694031 | .373978 | .727240 | .223876 | .223876 |
| 1% uniform | .693821 | .374014 | .726804 | .224714 | .224714 |
| Uniform | .673077 | .377528 | .683700 | .307692 | .307692 |
| Second harmonic | .690574 | .388906 | .772702 | .178689 | .237705 |

The short reader uses ages 1 through 9. For less error use 2,7,9,10,11,13,14,18,19. The latter choice followed a numerical search. Each set suffices by itself. The sum of absolute nonconstant coefficients for x falls from 69.155 to below 4.04. Include R₁ as an extra check and use y=3−4R₁ for tighter errors. At .0001 per rate, errors on x,y are at most .000404 and .0004 per preparation. The [8-count check](history_entropy.md) rejects two nonstationary controls.

**Why go beyond eight?** Two stationary controls agree through R₈ while yielding x=.271328 and .341523. R₉ separates them by .01323. Thus nine is the least horizon in this protocol for x, even with error-free statistics. Neither a minimal number of settings for x alone nor optimal conditioning is claimed.

## Finite verification

The real vector space of invariant stationary Hermitian inputs on this support has dimension at most ten. Restrict to the ten words with three colours of one kind and two of another. Common diagonal rotations preserve individual population blocks. If a commuting operator vanishes on this block it vanishes also on words with only one copy of the minority colour. Indeed the collective replacement of a majority colour by a minority colour maps their amplitudes vᵢ to vᵢ+vⱼ on each pair. This map is injective and the operator commutes with it by differentiating common rotations. The same argument applies to the all-equal word. Interchanging colours and rotating the common plane covers the support. Finally the sweep restricted to the ten words is cyclic. The [test](test_single_history.py) verifies a nonzero determinant modulo 5 with i mapped to 2 after clearing denominators. A commuting matrix is determined by its action on the cyclic vector. Since the sweep is unitary, the Hermitian part of its commutant has real dimension ten.

Use the [mean plane projector average](overlap_reference.md) M and the Hermitian real and imaginary parts of FʲM for j=1 through 5 as trace probes, in addition to M. They all belong to that space. For a named colour projector P at 481, return after n counts has effect 3 P Uₙ† P Uₙ P on invariant preparations. The factor three sums equivalent initial colours. Compute the traces for each probe and each proposed delay set. Both matrices including normalization have rank ten. Thus every invariant stationary linear comparison on this support is determined. The two outer-link coefficient sums use the stored rational weights, including a constant for R₀. The [entropy calibration](history_entropy.md) evaluates a further linear comparison.

For reproducibility the code multiplies M by 2520 and each layer by two to obtain Gaussian integer entries. The largest scaled n-visit propagator has norm 2¹⁹. Even a partial sum forming a match effect is bounded by 3·4¹⁹ by Cauchy–Schwarz. Moment products use at most five sweeps scaled by four. These integers are exact in binary64, with the final traces of products accumulated as Python integers. Rank and interpolation use rationals. The replay checks the three initial outcomes separately. A null vector through age eight, split into positive and negative parts of the stationary operator and normalized, gives the two controls above. The nullspace and failure to recover x are exact. The displayed rates for those controls use numerical diagonalization.

The calibration is supplied. It does not explain how the five holders would select this preparation, or equate their angular price with a source in a shared metric. The [overlap test](lens_energy.md) checks a proposed conversion.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.single_history"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_single_history"
~~~

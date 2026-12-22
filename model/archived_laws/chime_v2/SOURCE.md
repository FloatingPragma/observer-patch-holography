# A3 at the source of Chime II

**1 · Substrate.** Before any load kick, the unique least informative source relative to the reference below has independent thermal corner meters. It also gives fair fresh bits and the opening loads in the [recorded repair](../chime/SPHERE.md). The reference, the seven labels, the local excitation budget and the readiness requirements are architectural choices. The proof allows correlations and entanglement among competitors. It uses no final covariance or history moments.

## The comparison

Fix a sphere of H homes, a finite budget B of passes, a finite list of probe choices and an oscillator cutoff d ≥ 2. Allow an overflow outcome. A patch retains complete registers. A shared register occurs once, with the same identity on both patches. Partial trace or classical marginalization gives restriction. Use all home stars and the whole connected sphere, including its source registers, with any strictly positive weights. The whole patch distinguishes joint competitors by construction. This is a mathematical source cover. A receiver holding a load transcript has access to fewer data.

Use the following independent reference factors. Their restrictions agree.

| Registers | Reference | Constraints |
| --- | --- | --- |
| One label per home | Uniform on seven labels | None |
| One priority per home | Uniform on H ranks, collisions allowed | Every pair has zero probability of equal ranks |
| One bit per edge and pass, including unused bits, and one bit per sign choice | Uniform on each bit | None |
| Local five-mode monitors | Normalized identity | None |
| Empty report ancillas | Normalized identity | Each has zero probability of failing its ready test |
| Each corner oscillator | Proportional to exp(−βN), β = log(2)/2 | Mean number at most e = 1 − d/(2ᵈ − 1) |

The ready test selects a single neutral blank. The monitor's later sharp rays and path reference are prepared by specified apparatus. N has eigenvalues 0 through d−1. On the ideal oscillator use the ordinary number operator and e = 1. The number bound is an input calibration. Testing it on fresh copies would require a local number measurement before the first comparison. A truncated quadrature commutator cannot supply this identity at the top level.

## Why the minimum is unique

Let σ be uniform over distinct ranks, with every blank ready. Give each oscillator probabilities proportional to 2⁻ⁿ and leave each unconstrained register at its reference, independently of all others. Summing the geometric series and its derivative gives mean e. In the ideal limit the mean is one and both centred quadrature variances are 3/2 in units with action one. The reference has larger mean, approaching 1 + √2.

On a patch P containing k ranks, each ordered injection has exactly (H−k)! completions. Its marginal under σ is therefore uniform over injections. This also proves compatibility across overlaps. The support constraints force every feasible patch density ρ to live on the support of σ. Positivity excludes off-diagonal blocks into the forbidden subspace. On this support log σ − log τ is a scalar minus β times the sum of local numbers, with τ the restricted reference. Subtraction gives

    D(ρ ‖ τ) − D(σ ‖ τ)
      = D(ρ ‖ σ) + β Σᵢ (e − ⟨Nᵢ⟩ρ) ≥ 0.

This identity requires no commutation of ρ with N. It holds for the ideal normal densities too. The finite mean numbers bound the entropy by a sum of finite oscillator Gibbs entropies and finite-register log dimensions. Equality forces ρ = σ on the patch. Summing with positive weights proves uniqueness on the determining cover as required by [A3](../../../docs/BASIS.md#the-three-premises) and [the finite specification](../../../Lean/ObserverPatchHolography/CoreAxioms.lean#L158). The argument is a mathematical application of that specification.

The cap selects a thermal source. Halving the cap raises the optimizing multiplier. Removing it leaves the hotter reference. Moving from uniform labels to a reference assigning each outside label five times the weight of each single label changes the opening law from (1,5,1)/7 to (1,1,1)/3. Independent unbiased bits and a maximally mixed monitor follow relative to the declared reference.

## What survives stopping and recording

**2a · Observer measurements.** Both ends report the incoming and outgoing loads. At each odd sum exactly one fair bit is determined. A lower-address observer records the extra unit when that bit is one. At an even sum both bit values give the same pair. A legal complete record with its ranks, opening loads, S single homes and J odd appointments therefore has mass

    5ˢ / (7ᴴ H! 2ᴶ).

The same formula applies to a prefix through B with its overflow flag. Summing unseen labels and unused bits accounts for every factor. Extending B leaves earlier marginals unchanged. The [stopping argument](../chime/SPHERE.md) gives eventual termination almost surely. No selection on short runs is involved. This is a source probability pushed to a load record. For a separate entropy minimization on reduced histories one needs its reference and constraints. In particular, retaining a valid-ranks flag alone does not retain the oscillator number tilt.

## Checks

Run `.venv/bin/python -m model.candidate_laws.chime_v2.source`. [The audit](source.py) checks both ends of every appointment, replays the label, ballot and edge draws independently of the solver, and compares each spare placement on the four [load receipts](../chime/records). The load stream is reused. The original pure-meter runs give no samples of the new thermal source.

| Homes | Odd sums | Extra at lower address | Draws invisible through stop |
| ---: | ---: | ---: | ---: |
| 20 | 46 | 16 | 104 |
| 80 | 858 | 412 | 13,662 |
| 320 | 2,106 | 1,027 | 24,774 |
| 1,280 | 30,924 | 15,518 | 740,916 |

The audit solves for the tilt by bisection at d = 2, 4, 16 and 64. It checks the gap for a vacuum competitor and for an entangled pair with amplitudes √pₙ on |n,n⟩. This pair shares both thermal marginals and costs twice their one-site entropy on the joint patch. Likewise two identical fair bits have invisible correlation on singleton patches and cost log 2 on the pair. These controls explain the need for a determining cover. Replay of a seeded pseudorandom stream checks implementation. The minimum concerns its ideal source law.

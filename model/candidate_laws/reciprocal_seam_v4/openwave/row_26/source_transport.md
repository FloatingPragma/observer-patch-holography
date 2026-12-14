# A local action reading travels across four contacts

**The first four active sign histograms agree. On the fifth visit observer 291 repeats its own colour with probability .5921875 or .6921875.** A conserved difference of .8 moves from the right end to the left one place per visit. It is a difference of local correlations. The two trials start with identical colour counts and electric readings.

[Replay](source_transport.py) · [Records](source_transport.json) · [Checks](test_source_transport.py) · [Registered path](shared_relays.md) · [Open sign invariant](../calibration/INVARIANT.md)

## 2a · A terminal comparison

Use Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The wiring and priorities are archived. These are simulated follow-ups with supplied phase-coherent launches and common exterior. On 291–290–481–483–480 number the four links from 1. A visits 1,3 and B visits 2,4. All five count continuing records, including waits. Each terminal reading uses a fresh copy with no earlier interrogation.

Write |j⟩ for colour 2 at j and colour 1 elsewhere. Prepare

    (−2 |290⟩ + (1−i) |483⟩ ± 2 |480⟩)/√10.

At any visit read the odd sign of the active outer link and the active inner link on matched copies. Equivalently the left participant repeats its colour in one uniformly chosen [calibrated basis](live_source.md), with odd probability p = 3−4 Pr(repeat). The two active pairs cannot both be odd on this single-marker family, so the marginals also fix their joint sign distribution.

| Visit | Outer odd, minus / plus | Inner odd, minus / plus |
|---|---:|---:|
| 1 | .2 / .2 | .1 / .1 |
| 2 | .25 / .25 | .25 / .25 |
| 3 | .425 / .425 | .1 / .1 |
| 4 | .1 / .1 | .1625 / .1625 |
| 5 | .63125 / .23125 | .10625 / .10625 |

Record at launch whether 480 holds colour 2 and ignore the answer. This removes the distinguishing coherence. The fifth outer repeat is now .6421875 on either arm. No histories or misses are discarded. The equality through four visits concerns active parity on undisturbed copies. An inactive link or a different measurement can distinguish the preparations earlier.

## 1 and 2a · What flows

Let pᵢ denote the odd projector (I−Sᵢ)/2 or its mean. With all three colours available the electric price is common. Strip this phase and write Tᵢ=I−(1+i)pᵢ. At each stop use the upcoming matching. Give the two ends scores q₀=2p₁, q₄=2p₄. For the consecutive triple on links j,j+1 with upcoming active link a and inactive link b use

    qⱼ = pₐ + 2 Tₐ† p_b Tₐ,          Q = Σⱼ qⱼ.

Each positive score uses at most three holders. A terminal analyser may read b after one isolated turn at a. Alternatively on the tested plane use the [branch analyser](patch_charge.md) in the local visit order. With outputs 0 and (1∓1/√7)/2 its mean is

    mⱼ = (3pₐ + 2p_b + 2 Tₐ† p_b Tₐ)/7,
    qⱼ = 7mⱼ − 2(pₐ+p_b).

The replay uses this second route, independently of the five active visits. The three outcomes suffice on the common two-colour-plane support. The first formula for q applies to arbitrary colour inputs.

**Continuity at each visit.** Put p₀=p₅=0. Each inactive link b transfers to the right the signed amount

    J_b = q_{b−1} − q_b + p_{b+1} − p_{b−1}.

The two scores after the visit are q_{b−1}−J_b and q_b+J_b. Active links have zero current. To prove the first equation, write l=b−1, r=b+1. The [swap identity](../calibration/INVARIANT.md#why-both-ends-matter) gives the next left score as p_b+2T_b†p_l T_b = p_l+2T_l p_b T_l†. Pulling this back through the visit leaves p_l+2T_r†p_b T_r = q_b+p_l−p_r. Missing turns are identities. Reflection gives the other equation. Unpaired ends retain their score. Thus Q is conserved even at the intermediate stops, with the analyser order following the release.

For minus less plus the initial score difference is (0,0,0,0,.8). The measured current differences are −.8 successively on links 4,3,2,1 and zero elsewhere for those four visits. These are overlapping detectors. This comparison alone supplies neither a point trajectory nor a speed in space.

## Five visits suffice on every input

Follow the two equations above until each initial score reaches an end. Equivalently pull the end readings back through successive visits. From an A origin, with outer and inner active signs oₜ,iₜ at offset t, the initial scores are

    q₀ = 2o₀
    q₁ = o₀−i₀−o₁+i₁+i₂+2o₃
    q₂ = −o₀+i₀+i₁+2o₂
    q₃ = i₀+2o₁
    q₄ = −i₀+o₁−i₁−o₂+i₂+i₃+2o₄.

Summing gives

    Q = 2o₀ + 2o₁+i₁ + o₂+2i₂ + 2o₃+i₃ + 2o₄.

Reflection gives the same formula from B. The checks multiply all 243 columns exactly with dyadic entries. The ten sign matrices on the one-marker subspace have real rank ten, so these linear weights are forced. The two launches exclude even nonlinear recovery from the first four undisturbed active parity histograms alone. The conserved readings are 3.4, 2.6 and 3 for minus, plus and marked. Repeat errors ε cost at most 52ε per Q. At ε=.0001 all three remain separated.

**Action calibration.** The [registered contact](../../SPEC.md#the-local-comparison) has relative generator (π/2)p. In the five-visit product U change each exchange exposure from 1 to 1+λw using its displayed weight w. Hold the electric phases fixed. At zero, iU†∂λU=(π/2)Q by the product rule. This derivative is a mathematical interpolation. Only ordinary whole visits enter the measured formula. In particular at least one of the ten active probabilities is ≥Q/13 in every such window. Over long runs the same Q equals the mean of 9o+4i up to endpoint corrections vanishing with the inverse run length. The ordinary unweighted sum of active costs has different coefficients.

## Which entropy has this source?

On the [shared reference](overlap_reference.md), let H₃ⱼ be each consecutive triple entropy and H₂ᵢ the entropy of link i. Consider variations within the common plane support, propagated without measurements. The [local modular calibration](patch_charge.md) gives δH₃ⱼ=2s δmⱼ and δH₂ᵢ=s δpᵢ with s≈.5500725326. Each overlap pair is counted twice in the triple sum. The end terms cancel precisely at

    L = Σⱼ H₃ⱼ − (8/7) Σᵢ₌₂,₃ H₂ᵢ,
    δL = (2s/7) δQ.

The pairs here are **links 2 and 3**. This is a derivative at the reference at either phase, with no stationarity assumption on the variation. Subtracting overlaps just once changes the derivative toward the minus launch by s/140 across the first visit, because p₂+p₃ rises by .05. Thus 8/7 is necessary for conservation within this one-coefficient family.

**Finite control.** Write D for relative entropy of each trial marginal against the corresponding reference. Then

    (2s/7) ΔQ − ΔL = Σ D_triple − (8/7) Σ D_overlap ≥ (5/14) Σ D_overlap.

Partial trace bounds the first and last triple divergences below by their respective overlap divergences. The middle bounds their maximum. Equality to zero on the left forces all three triple marginals to agree. The reference therefore maximizes L at its measured Q. This argument uses the actual overlaps. It gives no identity with the [whole entropy](nested_stress.md), whose slope can change even at unchanged local marginals.

## Transfer control and scope

Replace colour 2 by a vacancy. Start the sector with the vacancy at 483 and a compensating colour at 482, reducing the outward field 483→482 from 6 to 5 on that verified bridge. Prepare the same two superpositions with the matching writes. Keep the exterior fixed during release. Now measure actual exchange signs with the joint electric writes. The ordinary colour-repeat calibration need not apply. From starts 0 and 1 the five-visit score rises by .033753 on minus and .057725 on plus. The complete sharp word and field distributions agree **between arms** at both starts. The first visit leaves 480 untouched. No additive correction from that instantaneous diagonal record, even with a different rule at each start, can conserve this score on both. Four score estimates at absolute sign error .0001 cost at most .0052 on the difference of changes, below .0239.

This is a local conservation and entropy test relevant to [G2 and G3](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293). A regional bulk interpretation of L, proper clocks, strain and momentum responses, stress normalization and the other Einstein premises remain open. For persistence and breakup it supplies a detectable invariant on equal-charge paths. Transfer to charged composites, independent separation work and absolute rest masses require further evidence.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.source_transport"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_source_transport"
~~~

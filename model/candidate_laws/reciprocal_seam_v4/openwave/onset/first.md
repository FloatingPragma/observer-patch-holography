# Can a pair wait without remembering that it is waiting?

**A stationary comparison with access only to the two words must apply the registered exchange at its first opportunity if it reproduces two specified later pure transitions.** Even without the later transitions, a nonzero probability of change at any finite count forces a nonzero first response in this class. The [registered law](../../SPEC.md#which-clock-and-which-order) supplies a release record. It leaves open whether this stronger continuity of the operation holds from formation.

[The thirteen sources](README.md) · [Replay](first.py) · [Predictions](first.json) · [Independent checks](test_first.py)

## A weak premise and a sharp bound

Use the same sharp preparations and zero reference as the [isolated pairs](README.md). The owners would count matched opportunities from their first agreed readiness, with no reset at release. This spanning sequence is supplied. Let x be the initial word including its link reading and y the exchanged word. Assume every opportunity acts by **the same quantum channel on this pair of words alone**. The channel may discard fresh apparatus after each use. It may consult neither a release bit nor a changing clock, private memory or environment retained between uses. A change in charge corresponds to y. Take fresh copies at each stop.

If the first probability p₁ is zero, the two-word output is exactly x as a ray. Every repetition gives the same report. More generally the second probability obeys

    p₁ ≥ (1−√(1−p₂))/2.

Write a single use as an inner-product-preserving map V followed by discarding the apparatus. This is the finite channel representation obtained by stacking its Kraus operators. In Vx the component at x has norm √(1−p₁). Write its normalized apparatus vector as e, taking any e if the component vanishes. The overlap of x⊗e with Vx has magnitude √(1−p₁). Applying V to the word in both preserves the overlap. Splitting the two outputs into x and y and using Cauchy gives

    √(1−p₁) ≤ √((1−p₁)(1−p₂)) + √(p₁ p₂).

Rearranging gives the bound, including p₂=0 by continuity. A real rotation by an angle between zero and π/4 attains equality for any p₂. If the **unconditioned** second reading on that clock were .99718856 within .0001, the first would exceed .47302. The archive has no such spanning measurement. A one-count wait followed by the first free visit gives zero and .49969808, violating the bound.

## What fixes the whole operation?

Let U be the unique registered one-contact visit on that preparation. Require the same channel to map the pure inputs u = Ux and v = U²x to v and w = U³x, respectively, with no conditioning on an activation flag. This uses two later transitions. It specifies no output for x. The two inputs span the sector and have nonzero overlap, since |⟨u,v⟩| = √(1−p₁ᵁ) = .70732024 and the determinant magnitude is √p₁ᵁ = .70689326.

Purity requires Vu = v⊗a and Vv = w⊗b for unit apparatus vectors. Preservation of the overlap gives ⟨u,v⟩ = ⟨v,w⟩⟨a,b⟩. Since the first two factors representing word overlaps are equal and nonzero, a=b. By linearity V acts as U with a common apparatus vector on the whole sector. Thus the first comparison already gives .49969808 and the entire free evolution follows. One later transition alone cannot force U in this class. A channel always preparing v agrees on u and gives .99718856 on x. The two pure transitions require their coherences too. Charge frequencies alone do not certify those premises.

## Which hypothesis is doing the work?

A deterministic decision using only unchanging readiness data must start immediately or keep waiting forever. Requiring eventual service rules out the latter. A fresh fair coin each time while parked, with a remembered switch to active service, starts eventually with probability one yet gives .24984904 and .62351880 at the first two opportunities. This control even satisfies the weaker two-count inequality. It uses a status bit. No new hardware would be needed to supply such a distinction when release records are readable.

The [parent c3 and c6](../../../reciprocal_seam/SPEC.md#declared-construction) relate participating comparisons to record counts. Neither requires another comparison, suppresses access to a release record or identifies the primary and continuing maps. The uniqueness result removes a waiting interval only **within** the stated channel class. It does not choose a physical tick for the first opportunity, certify a hidden exchange trajectory or modify v4.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.onset
.venv/bin/python -B -W error -m "$m.first"
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_first"
~~~

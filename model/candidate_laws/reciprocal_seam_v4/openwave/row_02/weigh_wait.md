# Can a holder tell an active contact from a wait by its energy cost?

**Yes, for an extra phase paid only on contact.** With a calibrated coherent launch the simulated returns bound that extra phase relative to a wait to within 0.000019 radians of zero modulo 2π. A cost paid equally on both remains invisible. This tests the registered rule against alternatives and leaves row 02 open.

[Records and predictions](weigh_wait.json) · [Inversion](weigh_wait.py) · [Controls](test_weigh_wait.py) · [Preparation](STAGGERED.md)

## What the observers compare

Use fresh releases on the 25 Level 1 holders and the reciprocal electric writes of the [two-return calibration](one_calibration.md). Wiring and priorities come from release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The reported frequencies come from simulated follow-ups. No launch is inferred from the settlement.

1. Holder 40 starts the lower in background f = −1 and asks on separate copies whether it has returned after 6 and 12 continuing records, including waits.
2. On fresh copies holder 0 at the end asks for its own return at count 12 in each background f = −1 and 0. The [four sharp banks](staggered.json) leave two assignments.
3. In f = −1 prepare the **real equal sum** of the placements at 0 and 4, including their writes. Holder 0 asks once at count 6. The [earlier simulation](tomography.json) saved the seed and fitted spectrum. We regenerated its first bank and now save the individual count. Of 2⁵⁰ trials, 717,233,615,638,396 return yes. The interval is .63703130 to .63703154, rounded outwards. All misses count.

| Sign of electric coefficient at positive exchange | Extra phase on contact minus wait, radians modulo 2π | Predicted yes probability |
|---|---:|---:|
| Positive | −.00001859 to +.00001681 | .63690 to .63716 |
| Negative | −1.570814 to −1.570777 | .11287 to .11313 |

The coherent preparation requires a phase reference independent of the sign under test. Reverse that reference and the two answers exchange places. A relative phase of π/2 or a record distinguishing the launch sites removes the distinction. This is a consistency test using previously simulated settings.

## Why the end matters

Let an extra price μ apply when the lower participates and ν when it waits. Write λ = μ−ν. During a count P projects onto the endpoints of active contacts, X exchanges those endpoints and vanishes elsewhere, and E lists squared electric costs. Test the generators

    H = χ E + g(P−X) + λP + νI.

Registered v4 has λ = ν = 0. We use the same g > 0 and χ on both short contact branches as in the [home calibration](one_calibration.md). At each count P commutes with the generator. The extra phase can be factored out of each active two-site rotation. Move each bond phase to the end of the sweep by diagonal rephasing of the path. Along a tree one can choose the initial site phases successively so the two accumulated phases agree just before each crossing.

Each interior holder participates twice per sweep, each end once. After removing the common 6ν+2λ each end gains a relative factor exp(iλ). The first two returns at 40 cannot reach either end and return. With p, A = 1−p, b, D and σ as in the [end calculation](end_sign.md), holder 0 therefore gets

    z = A² + p²A − 2p A^(3/2) cos[g + λ + 3σ(b+D)/2].

For each sign, bound the numerator A²+p²A−z and positive denominator 2p A^(3/2) separately. Take both signs of arccos, subtract the known phase interval and intersect across backgrounds. All four arcs per background lie inside (−π,π) here. The intervals include a 10⁻¹⁰ numerical pad. An unknown local end phase could imitate this correction in the endpoint returns. The test assumes the same contact rule at the end.

## Why sharper charge measurements alone cannot decide

Write Z for the alternating signs along the path. Since ZXZ = −X, the replacement

    (χ, λ, ν) ↦ (−χ, −2g−λ, −ν)

gives −ZHZ. Every ordered product of propagators is conjugated entrywise and sandwiched by Z. A sharp launch and any sequence of diagonal charge projections give identical probabilities, even with waits and adaptive choices. A real adjacent sum becomes a difference, which explains the coherent test.

For each surviving box evaluate the six actual contact layers at its midpoint, dropping a scalar electric cost. For half-widths δg, δχ and δλ the one-count operator difference is at most 2δg+3δχ+δλ at f = −1. Integrating the exponential difference and telescoping the six factors bounds the unit-vector error by six times this number. The same bound applies to any terminal probability by the pure-state trace distance. The two original simultaneous sampling allowances each have 99% coverage, hence at least 98% jointly by a union bound under their sampling models.

Adding νI multiplies every alternative at a given stop by the same phase. No precision improvement in these fixed-number comparisons can give an absolute price per lower. To weigh a physical excitation one still needs a comparison with different exposure to that excitation and an independently calibrated energy reference, or a proved relation connecting a measurable inertia to its rest energy on the same preparation.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_02
python -B -W error -m "$p.weigh_wait" --mounted
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_weigh_wait"
~~~

# Can three overlapping triples use one colour preparation?

**Yes, even with all four contacts active.** One preparation on 12–16–0–4–8 gives every consecutive triple the [calibrated reference](patch_charge.md). A second gives every triple the uniform 26-channel comparison. The agreement holds for their mixtures and at every undisturbed count. A control matching all three triples at launch fails one count later.

[Calculation](overlap_reference.py) · [Local frequencies](overlap_reference.json) · [Independent tests](test_overlap_reference.py)

**2a · Observer measurements and effective quantum fields.** These simulated releases use Level 1, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. This path is a held-exterior extension. The [Level 4 realization](shared_relays.md) has four global bridges and the same operators. Give each holder a colour and hold the exterior fixed. On this colour sector exchanges leave all charges and fluxes unchanged. Only the relative colour operation enters. Each holder counts continuing records from release, including waits. Priorities along the path are 6,25,24,27. A visits links 1 and 3, B visits links 2 and 4. Repeat AB. Observe one region on each fresh copy and retain every answer.

## One construction for all three regions

First work in a common two-dimensional colour plane. In the convention with the common electric phase removed, an [active visit](../../SPEC.md#the-local-comparison) is

    V = (1−i)I/2 + (1+i) Swap/2.

Write F for the five-holder sweep B after A, and f for the corresponding isolated triple sweep. Use left contact first on the first and third triples, right first on the middle one. The first and third thus use the reflection of the earlier ordered triple.

In two colours the symmetric and two mixed branches have ranks 4,2,2. The alternating ray is absent. Their sweep multipliers are 1 and (±√7−3i)/4, as seen by restricting the three-colour sweep. Let S,L,H be the calibrated total weights from [the local entropy test](patch_charge.md#a-precise-consistency-test). Set

    a = (L−H)/√7,    α = S/4 − a,    β = a + i (L+H−4α)/3.
    D = α I + Re(β f),       Re(X) = (X+X†)/2.

The three eigenvalues of D are S/4, L/2 and H/2. Average over a **common** uniformly rotated plane in three colours. Each branch then has uniform weights within its full rank 10,8,8. Indeed the rotation average commutes with every collective colour rotation, hence belongs to the span of the six permutations on a triple. This is the three-factor Schur–Weyl identity. The permutations act trivially on the symmetric part and as the same two-dimensional representation on each mixed copy. Commuting also with f leaves only a scalar on each distinct branch. Rotations preserve the weights and the exclusion of the alternating ray.

To obtain all three reductions at once, prepare in the plane

    ρ = (α/4) I + Re(γ F),      γ = β / [(3−i)/2]².

Tracing out a leaf of a path leaves (3−i)/2 times the remaining sweep. Its only visit has that partial trace and every other factor passes through the trace on the same side. Eliminate two leaves in succession for any consecutive triple. The identity gives a factor four, so each reduction is exactly D and the full trace is one. Since F is unitary, the least eigenvalue is at least α/4−|γ| > .000699. The [rational check](test_overlap_reference.py) uses the earlier bracket on the entropy slope. Thus a positive mixture of projectors suffices.

The whole preparation commutes with F. After A, replace BA by AB in the formula since A(BA)A† = AB. The same leaf calculation gives the isolated triple evolved through its own first visit. After B the input returns. This proves agreement at every count before making any selections. The common plane rotation commutes with every visit. The code implements the rotation average by expanding the five factors I−|v⟩⟨v| for the omitted unit ray v. On k chosen factors the ray moment is the symmetric projector divided by its trace, or 2/(k+2)! times the sum of the permutations. The resulting 243-dimensional preparation is block diagonal in the total colour counts. No coherence between different total inventories is required.

## A finite change on the same five

Still in the plane, use the uniform five-holder distribution with probability 8/13. Otherwise choose two disjoint pairs uniformly, put each in its odd singlet and leave the fifth colour uniform. Any two holders are a chosen pair with probability 2/10 in the latter experiment. Their odd probability there is 2/10 + (8/10)/4 = 2/5. The complete mixture gives 4/13. It commutes with every permutation and therefore with every visit.

After the common plane average the triple has no alternating component. Permutation symmetry now makes the two mixed weights equal. The sum of the three pair odd projectors is 3/2 on the mixed part and zero on the symmetric part, so the weights are precisely (10,8,8)/26. This proves the simultaneous comparison also for any fraction of this mixture added to the first preparation.

In particular, for a fraction t, **each** triple gives p(t) = .2238760453 + t(4/13 − .2238760453) to displayed precision. The derivative of each triple entropy at zero is 2s p′ = .09221005 nats per unit fraction by the [timed modular identity](patch_charge.md). The three readings overlap. Summing them would count shared contributions more than once.

## A launch-only control

In the plane sum the three D distributions, each tensored with independent uniform colours on its two omitted sites. Subtract the two adjacent overlaps, each the shared pair distribution tensored with three uniform colours. Tracing successively from either end cancels the extra terms and gives the same three reductions. Each D has least eigenvalue above .096. The pair has largest eigenvalue below .259 from its odd rate p and three equal even weights. The control is positive since 3 × .096/4 exceeds 2 × .259/8. Rotate the same way as before.

Before B at count one, holders 16 and 0 can distinguish these preparations by their odd frequency. The joint stationary reference predicts **.22387605**, the control gives **.23040703**. An error of .001 per frequency leaves them separated. Independent two-colour propagation verifies the difference. The receipt gives all four odd rates in path order in units of 10⁻¹⁰.

These preparations are supplied. The theorem covers single-stop measurements on undisturbed copies. An earlier tag replacement or recorded colour can change correlations crossing the triple boundary. The [live echo](live_echo.py) needs its own propagation. This construction establishes neither an additive whole-ball entropy nor a physical area or gravitational response.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.overlap_reference"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_overlap_reference"
~~~

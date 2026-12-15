# How much does the receiver pay when 290 shifts one contact?

**Two orders of the same displacement give a receiver loss slope equal to the pressure at 290, in independently calibrated contact units.** Their mean includes the correction for motion in the [five-slot experiment](strain_overlap.md). The ruler measures a change of exchange strength. Ordinary waiting time fails its calibration. And the loss cannot all have entered the guide. Two stationary signals give different loss slopes while both restored guide prices have zero slope.

[Match probabilities](strain_work.json) · [Calculation](strain_work.py) · [Independent checks](test_strain_work.py) · [Pressure from face currents](pair_pressure.md)

## 2a · What the holders vary and record

Use 288–291–290–481–483–480 in that order, numbered 0 to 5, on Level 4,
release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
These are calculated follow-ups on the [same preparations](strain_overlap.md).
Use equal charges and fixed exterior. Match continuing counts, including
waits, up to an agreed stop just before A or B. Supply a terminal apparatus
there. Each reading uses a new launch with no earlier probing. Its slots
are separate from the ordinary guide records.

At 290 let a be the active link, b the idle link and c the active link at
the other end of b. Displace an amount s from a to b. Use the strengths
below, making one experiment in order a,b,c and one in order c,b,a.
Include the untouched 45 turn at B. At s=0 either order gives precisely
the ordinary visit.

| Stop | a at 1−s | b at s | c at 1 |
| --- | --- | --- | --- |
| A | 12 | 23 | 34 |
| B | 23 | 12 | 01 |

Take a replica contact with the same electric charges in both orientations
12 and 21, here denoting **colours**. Prepare their equal superposition with
relative phase 1 or i. Orientation 12 selects the ordinary visit U₀ and
21 the displaced operation Uₛ, coherently. Supply the control, holds,
and compensation of common phases, including the receiver's free phase.
Fix the relative phase with the all-equal blank. The signed fringe is
sensitive to a phase offset even if all material probabilities agree.

The two receiver holders read their colours in one uniformly shared choice
of the [four bases](one_visit.md). Count every trial. If m is the probability
of a match, the odd probability is 1−2m and the mean swap sign X is 4m−1.
The [registered odd gap](../../SPEC.md#the-local-comparison) is π/2 in
angular units per visit. At initial relative phase i the receiver therefore
loses (π/4) X. For phases 1 and i, X respectively gives the real part and
negative imaginary part of M(s)=⟨U₀†Uₛ⟩. All values below use loss divided
by π/4.

| A launch | Slope abc | Slope cba | Mean slope | Mean loss at s=1/2 | Mean loss at s=1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Dephased | 1/6 | 1/6 | 1/6 | 11/300 | 0 |
| Outer | 1/4 | 1/4 | 1/4 | 7/120 | 0 |
| Inner | 1/3 | 1/3 | 1/3 | 19/150 | 1/6 |
| Moving + | 0 | 0 | 0 | −17/200 | −1/4 |
| Moving − | 1 | 0 | 1/2 | 31/200 | 1/8 |
| Singlet | 1 | 1 | 1 | 2/5 | 1/2 |

The two moving preparations are the marker at 291 plus or minus i times
the marker at 481, normalized. The singlet uses all three colours. The
finite losses and the slopes answer different questions. In particular
one full displacement misses the dephased versus outer contrast entirely.

## 1 · Which spacing is additive?

Call the swap on edge j Fⱼ and the odd projector Pⱼ=(I−Fⱼ)/2. On the
short positive branch of the registered generator, remove the common
phase and label the turn by

    Rⱼ(x) = (I+i x Fⱼ)/(1+i x) = exp(−2i atan(x) Pⱼ).

Use a separate sharp marker to calibrate the coordinate. Transfer probability
p gives x=√[p/(1−p)]. The registered turn T has x=1, a wait has x=0.
A sign outside this branch would need an interference measurement.

One consistency condition singles out this coordinate. Require two ways
of ordering three pair comparisons of shared offsets to agree, the
Yang–Baxter relation. On neighbouring edges a,b compare the products

    Rₐ(x) Rᵦ(z) Rₐ(y)     and     Rᵦ(y) Rₐ(z) Rᵦ(x).

Their numerator difference is i(x+y−z)(Fₐ−Fᵦ) by F²=I and
FₐFᵦFₐ=FᵦFₐFᵦ. The all-equal signal fixes the common phase. Agreement
for every input therefore forces z=x+y. If the offsets add and the
calibration is continuous, this forces a linear coordinate with its scale
fixed by the registered turn. Route consistency is a tested criterion
for a proposed ruler. Free motion does not require these two programmes
to agree.

**A test using ordinary visits.** Put 211 at 291,290,481 and choose x=y=1.
Give the middle link twice the ordinary duration, two successive native
turns. This makes a full swap. The two probabilities of finding 2 back
at 291 are **1/4 and 0**. In the additive ruler the middle operation
would instead be R(2), with sharp transfer 4/5, and both returns would
be 1/5. Thus a duration in local visit units fails this criterion even
on three holders.

## 1 · The pressure and the finite prediction

The derivative of the ordered action is G=iU₀†∂ₛUₛ at zero. Its expectation
equals the normalized loss slope −Im M′(0). Since iR†R′=2P/(1+x²), the
two orders give

    G_abc = 2Tₐ† Pᵦ Tₐ − Pₐ,        G_cba = 2T_c† Pᵦ T_c − Pₐ.

The first equals the [relay excess](strain_overlap.md). Independently
the [momentum current](pair_pressure.md) is −2Pₐ on the active face
and 2Tₐ†PᵦTₐ + 2T_c†PᵦT_c on the idle face. The mean loss slope is
therefore exactly the centred pressure S at 290 on **every** input.
The moving minus row forces equal weighting among constant mixtures.
The sparse check compares both operators on all 729 colour columns at
both origins. External correlations can be retained.

**Only native turns are needed to infer this slope under the ruler.**
Read M(1) and also D, the overlap with U₀ when a and b are both whole
swaps, each made of two registered turns. Keep c and the order unchanged.
Multiplying the two linear numerators gives the exact interpolation

    [1+i−s(1−s)] M(s) = (1+i)[1−s+s M(1)] − s(1−s)D.

Thus, with X₁ and Xᵢ denoting receiver signs for the two phase choices,

    −Im M′(0) = Xᵢ(1) + [1−X₁(whole)−Xᵢ(whole)]/2.

Absolute error ε per match probability costs at most 8ε on the mean slope.
Errors below 1/192 separate dephased and outer. The [receipt](strain_work.json)
also checks both quadratures at the held half displacement using supplied
fractional gates with transfer 1/5. Errors below 13/4800 per match resolve
the two half-displacement losses. These are sensitivity requirements with
calibrated settings.

**Change the exchange law.** Use R(κx) with κ positive. Compare the same
face rule evaluated at the changed turns, without assuming it still
conserves the same scores. The mean derivative now weights the two
transported odd projectors by κ and Pₐ by −2κ/(1+κ²). Proportionality
to the face rule requires κ=1. A marker at 483 has zero Pₐ and nonzero
transported odd rate, fixing the multiplier, and a marker at 291 has
Pₐ=1/2. At κ=1/2 the two markers in order 291,483 give slopes −.35,.05
against face predictions −.4,.1. No common gain repairs this test.

## 2b · Why the receiver needs a controller

Restore the usual next matching. On the one-marker preparations stationary
through both visits the original ensemble commutes with the next active
price and with the conserved total Q. Indeed each layer on this sector
is identity on its even part and −i on its odd part. The
[total at the next origin](phase_source.md) is a polynomial in the
corresponding sweep and its adjoint. At zero displacement the ensemble
arrives unchanged. The derivative of either mean price on the displaced
branch is consequently zero, by the trace of a commutator. Discarding
the receiver simply mixes the displaced and ordinary branches equally.

Yet the receiver loss slopes on outer and dephased differ by **π/48**.
Even an arbitrary common conversion of either restored price with a
preparation-independent offset cannot supply that difference. For the
dephased marker the guide is unchanged at *every* displacement, while the
receiver loses 11π/1200 at half displacement. Leaving a copy of the
orientation in an unread register removes all receiver loss at phase i
and preserves the entire terminal guide distribution.

This identifies a source-derived response to a measured change of contact
strength. A physical work law still needs the cost of the coherent
controller and an independent relation between the exchange coordinate
and a measured change of proper length. Neither the pressure identity
nor a longer guide alone supplies those premises.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.strain_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_strain_work"
~~~

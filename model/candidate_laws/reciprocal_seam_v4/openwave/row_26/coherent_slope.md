# Does the score histogram determine the entropy response?

**The moving pulse gives two different slopes on the same preparation.**
The entropy of the 27 resolved labels changes by **.604417** nats per
unit perturbation. Retaining coherence between score bands gives
**.525598**. An additional pair comparison distinguishes the two
calibrations even before the perturbation.

[Survey calibration](survey_kernel.json) · [Ordered labels](moving_source.json) ·
[Calculation and checks](test_coherent_slope.py) · [Triple instrument](exterior_balance.md)

## 2a · Which readings distinguish them?

Use the [Level 4 guide](bend_action.md) 288–291–290–481–483–480, numbered
0…5, release `20261203-electric-seams-v1`, seed 2026120113, manifest
SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
Keep the fixed exterior, equal charges and supplied colour frames. Start
before B. Compare 291–290–481 at count one before A and 483–481–290 at
count two before B, counting continuing records including waits. Use
independent fresh copies. These are calculated follow-ups.

At the [prepared reference](survey_kernel.py) take the ordered labels on
one set of copies. On others use [four common bases](one_visit.md) to
read the three pair odds p₁,p₂,p₃ for first–middle, middle–last and
first–last. Each is one minus twice its match rate. Compare p₃−p₁.
The reference gives **.136655**. A terminal score measurement with
its answer discarded before the pair tests gives **zero**. Indeed the
difference of those two odd projectors has matrix elements only between
the two mixed score bands. The score probabilities themselves agree.
An error .01 per match rate costs at most .08 on this two-arm control.

Use the [plus launch less the minus launch](bend_action.md) as a direction
δ. Compare the two raw arms on the same terminal instruments. This yields
the derivative inputs by linearity. For a direct small change, both signs
of the reference plus tδ at |t| = 1/300000 are admissible. The uniform
component exceeds 729|t| and the launch projectors are orthogonal.
The test also compares centred entropy differences at that step.

## How the two slopes follow

Write s,l,h,a for probabilities of the four bands in increasing order,
with projectors S,L,H,A of ranks 10,8,8,1. Put M=L+H, k=√3/2 and
D=k(H−L). For the ordered score q the reference probability per label
is proportional to exp(−βq), β ≈ 1.208833. Thus the label entropy slope
is β δ⟨q⟩ = β/2. Grouping the labels into four probabilities is useful
for the calculation. Taking the entropy of just four bins would change
the question.

For the full regional comparison let Pᵢ be the three odd projectors.
The common colour symmetry of this reference restricts its comparison
matrix to the [six permutations](ordered_reference.md). Put

    eᵢ = pᵢ − mean(p),    d = k(h−l),    u = (l+h)/16,
    R = Σ eᵢPᵢ/6 + dD/12,             r² = Σ eᵢ²/96 + d²/192.
    ρ₀ = (s/10)S + uM + aA + R,        R² = r²M.

On M the centred pair signs Pᵢ−M/2 restricted to that band have trace
products 4 for equal indices and −2 otherwise. They anticommute with D,
with tr(D²) = 12. This gives the reconstruction and
the two mixed eigenvalues u±r. Both are positive. The test checks the
matrices against the prepared modes independently.

The entropy derivative at this reference is the change in the mean of
the fixed operator −log ρ₀. The constant from differentiating the trace
vanishes. Writing c = atanh(r/u)/r gives

    −log ρ₀ = −log(s/10) S − ½ log(u²−r²) M − log(a) A − cR.

On either indicated triple the measured changes of the three pair odds
are (0,0,1/4), and those of S,M,A,D are (−1/6,1/6,0,1/4).
Consequently the coherent slope is

    [log(s/10) − ½ log(u²−r²)]/6 − c(e₃/24 + d/48).

The interval check gives (.525597,.525599). The new preparation need
not retain the symmetry to evaluate this first derivative. The instrument
uses the reference coefficients and the actual changes of pair odds and
band frequencies. No numerical differentiation of tiny rates is needed.

## Resolution and an optional weak comparison

At fixed calibration the band coefficients of −log ρ₀ span less than
4.11 and the absolute pair coefficients sum to less than 2.77. With
total variation error ε per label list and absolute error ε per pair
match rate, allow (2 × 4.11 + 4 × 2.77)ε for the coherent slope and
7.26ε for the label slope on the raw arms. At ε=.002 the combined
allowance is below .054 against a gap above .07881.

Alternatively supply a two-outcome meter for each fixed reference
operator J, either −log ρ₀ or the diagonal label surprisal. Both
spectra lie in (0,8). Use the positive square roots of the effects

    I/2 ± (J−4I)/32.

Each outcome probability lies between 3/8 and 5/8. A plus-outcome
contrast on the raw launches is the corresponding entropy slope divided
by 32. The two contrasts differ by more than .00246. Absolute error
.0005 on each of four rates suffices, including meter calibration.
This weak joint detector is an additional apparatus. The pair and label
protocol already distinguishes the slopes.

## 2b · Scope

The surveyed kernel predicts the label slope at this calibration.
Carrying that prediction into a gravity argument requires identifying
which regional observations define the physical entropy and which
distinctions are discarded. Measuring only the ordered scores
does not settle that choice, a physical area or a common stress.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_coherent_slope"
~~~

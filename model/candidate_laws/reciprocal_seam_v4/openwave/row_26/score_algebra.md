# Which colour comparisons can share the ordered modular flow?

**The survey calibration retains an interference signal within two score bands.** A single extra same-colour comparison on 291 and 481 rules out extending that flow to the full pair readings within the same triple algebra. The active mechanical pressure and the unrestricted colour current each fail separately there.

[Survey and preparation](survey_kernel.md) · [Four frequencies](regional_labels.md) · [Checks](test_score_algebra.py)

## 2a · A held comparison before B

Use the Level 4 follow-up on 288–291–290–481–483–480 indexed 0…5, release
`20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
Keep the exterior fixed and remove the common electric phase. Holders count
one continuing record per visit including waits. A serves 12 and 34, B serves
01, 23, 45. Use fresh copies of the supplied periodic reference with B next.
Read the ordered labels on 123. Use the independently chosen survey slope
β ≈ 1.208833245 throughout.

Write S for a swap, P = (I−S)/2 and T = (I+iS)/(1+i). On this triple

    R = S₂₃ S₁₂,     C = P₁₂+P₂₃+P₁₃,     D = i(R−R†)/2,
    q = P₂₃ + 2 T₂₃† P₁₂ T₂₃ = C+D.

With λ = (3−√3)/2 and ζ = exp(2πi/3), the four score sectors have

| Sector | s | l | h | a |
|---|---:|---:|---:|---:|
| q | 0 | λ | 3−λ | 3 |
| Rank | 10 | 8 | 8 | 1 |
| R | 1 | ζ | ζ* | 1 |

The four frequencies at per-label weight exp(−βq)/Z imply
p = ⟨C⟩/3 ≈ .14888055 and d = ⟨D⟩ ≈ −.19875671. The
[steady guide identity](steady_source.md) gives ⟨q⟩ = o + p₁₂ + p₂₃
where o is the mean outer odd rate. Indeed each link's odd rate is unchanged
by its own turn, and periodicity fixes it across the other visit. Thus

    p₁₃ + d = o ≥ 0,     (p₁₃−p)/2 ≥ −(p+d)/2 > .02493.

On a fresh copy compare 291 and 481 in one uniformly shared choice of four
[common bases](pair_pressure.md). The probability of matching is
(1−p₁₃)/2. If all three signs were retained with q as modular generator,
they would agree by invariance under R, which is a polynomial in q. Even one
sign together with q generates the other two by conjugation. This argument
allows central shifts of the generator in a unital observable algebra. One
extra binary question suffices, while the four frequencies alone pass.

For the supplied mixture, p₁₃ ≈ .22614975. The match deficit exceeds .03863.
With exact stationarity and calibration, errors ε on the match and each
of the l,h,a frequencies cost at most 2ε on the deficit since
p = (l+h)/2+a in frequency notation. Check the separate active pressure
K₂₃ = −2p₂₃ as well. Its measured input is .13099692, over .01788
below p.

## 1 and 2a · A coherent restriction that works

Let Eⱼ project onto sector j. Keep a binary flag for q below 3/2,
F = Eₛ+Eₗ, preserving all comparisons inside each band. A coherent
flag instrument is supplied. Measuring all four scores and then forgetting
which one occurred would erase the interference needed below.

On the [common colour average](ordered_reference.md) the four sectors each
carry one irreducible colour representation. Only l and h are equivalent.
Consequently the only possible cross-sector terms connect l to h.
The restriction to the block algebra M₁₈ ⊕ M₉ with the ordinary trace is

    σ = FρF + (I−F)ρ(I−F) = exp(−βq)/Z.

Here ρ represents the full triple comparisons. The test contracts the actual
six-holder preparation and verifies the equality. This algebra retains all
27 individual score labels. The entropy derivative is β δ⟨q⟩ at this
reference, with multiplicities included. In both blocks the separation is λ.
Thus for every retained effect X, one finite modular step satisfies

    u* = 2π/(3βλ) ≈ 2.73287874,
    σ^(iu*) X σ^(−iu*) = R† X R.

The relative phase in each block is ζ*. The physical control is two
booked exchanges, 12 then 23. It differs from an uninterrupted sweep.

To test that the action is observable, take independent coherent launches
in the basis 122, 212, 221 on the triple. Let S₀ = (1,1,1)/√3 and
L = (1,ζ,ζ*)/√3. Prepare (S₀ ± L)/√2, apply 0, 1 or 2 cycles R, then
the ordinary B visit. On separate copies 481 records colour 1 before or
after B. Subtract before from after and compare the two launches. The
signed readings are

    −.57735027,    −.21132487,    +.78867513.

Both launches and their cycles lie in the lower band, so this reads the
compressed current directly. Reversing one cycle gives the third value.
Resolving q before the cycles gives zero contrast. Allow 4ε per contrast
for absolute error ε per probability, conditional on calibrated launches.

## Why the unrestricted pass or current also fails

For this common colour average, put b = tr(ρ Eₗ S₁₃ Eₕ).
Swaps exchange l and h and the diagonal part of each P is C/3.
Thus −Re b = p₁₃−p > .04986. Irreducibility gives
EₕρEₗ = (b/8) Eₕ S₁₃ Eₗ. A unital algebra containing q and X includes
Y = Eₗ X Eₛ X Eₕ. Any reference invariant under q must give ⟨Y⟩ = 0,
since its two end scores differ. Instead

    ⟨Y⟩ = (b/8) tr(Y S₁₃).

For a single colour pass X = Nⱼ the absolute trace is 5/9. For the
single-turn colour current X = Tᵢⱼ† Nⱼ Tᵢⱼ − Nⱼ it is 5/6.
The test expands 3Eₗ = I + ζ*R + ζR², 3Eₕ = 3Eₗ* (entrywise conjugation)
and 6Eₛ as the permutation sum. With 2X integral over the Gaussian integers,
the squared modulus after multiplying by 216 is exactly 120² or 180².
Common rotation covers any chosen colour ray. This excludes unrestricted
access even to that one X in the same q-flow algebra. It allows recording X
on separate, unflagged copies.

## 2b · Consequence for gravity

The [G2 comparison](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293)
asks whether the normalized regional generator measures the stress governing
matter. The flag sends every P to C/3. This discards the independent
[pressure reading](pair_pressure.md). There is no obstruction to comparing another triple on fresh copies.
For example, a supplied common Weyl rotation on 123 and a booked cycle
there each preserve q on 123. Averaging the rotations removes the 43
correlation in the reflected 432 score and leaves P₂₃ + 2/3. This
comparison uses the second region on a changed preparation. The effective
pair measurement includes the discarded cross-band terms on 123.

A proof using separate material records still needs a calibrated implication connecting them to the regional
response. The modular parameter above has no established conversion to
proper time. The booked cycles provide a comparison at selected increments
on one region, without establishing a common clock or dynamics on overlaps.

Run from the repository root.

```sh
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_score_algebra.py
```

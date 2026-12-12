# What a two-mode filter could recover

On fresh copies of the compensated release, an observer equipped to
collect two specified modes, count their total occupation coherently
and filter the surviving qubit would succeed on **more than 16.58% of
heralded releases**. Among these successes the squared Bell overlap
with the retained reference would be **above 0.9452**. The observer
could check it by comparing the three aligned Pauli products, using
`(1 + XX − YY + ZZ)/4`. The filter must announce success independently
of the subsequent reference setting and outcome. Keep all successes.

This is a prediction for **additional apparatus**. Observers 52 and 56
supply only the [electric comparisons](../electric.json) on matched
copies at 1,353 different waits of their own continuing records. Their
[reader and error bound](../PROOF.md) give the [compensated
limits](../verdict.json) used here, rounded outwards to W > 0.013654
and L ≤ 0.019096. Keep that same ensemble, calibration and isolation
of the reference. Define the two modes at release and transport the
collector basis by the specified free rotation to the chosen wait.
We allow arbitrary occupations with finite second moments. No source
estimate of the one-quantum probability enters.

## From the measured moments to two modes

Use the [receiver convention](../PROOF.md#what-rules-out-a-replacement).
Write Dᵢ for column i of the rounded two-row contraction D, and M for
its **entrywise conjugate**. Let d have components Dᵣᵢ in reference
then mode order. B has reference blocks Bᵢⱼ = cᵢcⱼ Tr_field(aⱼ†aᵢ ρ)
for real signed sensitivities cᵢ. This positive first-order matrix has
trace L. Define

~~~text
bᵣ = Σᵢ Mᵣᵢ cᵢ aᵢ,     Gᵣₛ = [bᵣ,bₛ†],
S = Σᵣ bᵣ† bᵣ,          Tᵣₛ = bᵣ† bₛ.
~~~

In equations on the joint system S acts with the identity on the
reference. Angle brackets denote expectation per heralded release.
Direct contraction of the indices gives

~~~text
⟨T⟩ = ⟨d|B|d⟩,          ⟨S⟩ = tr[(I ⊗ M†M) B] ≤ L,
Z = Σᵢ Dᵢ† Bᵢᵢ Dᵢ ≥ 0,   W = ⟨T⟩ − Z − L.
~~~

First, **on the normalized matrix B/L** the contraction M is a
two-output Kraus operator. Complete it to a trace-preserving channel
by preparing any fixed qubit for the complementary effect I−M†M.
The first branch contributes ⟨T⟩/(2L) to the overlap with
(|00⟩+|11⟩)/√2 and the other contributes a nonnegative amount.
Thus the overlap is at least (1+W/L)/2 > 0.8575. Positive W ensures
L > 0. Normalizing B by its trace reweights occupations. This argument
alone gives no trace-preserving extraction from the full field.

For the field filter use the [detector inequality](MINORS.md) with
γ = 0.0928. In the above order, put U = I ⊗ M and
A = I + Σᵢ DᵢDᵢ† ⊗ |i⟩⟨i|. For h = |00⟩+|11⟩, U†h = d.
The checked Schur complement gives A ≥ U†(I+γhh†)U. Taking the
trace against B yields L+Z ≥ ⟨S⟩+γ⟨T⟩. Consequently

~~~text
W ≤ ⟨αT − S⟩,          α = 1−γ = 0.9072.
~~~

This subtraction is on the full comparison. No allocation of the
unknown diagonal terms to particular occupations is needed.

## A check without the detector improvement

Take γ = 0, using only ⟨S⟩ ≤ L and Z ≥ 0. The optical calibration
must enclose the larger and smaller eigenvalues of G respectively by
g ∈ [0.08568,0.08569] and f ∈ [0.06430,0.06431]. The mode calibration
is separate from the errors on W and L. Let N₂ count quanta in the
two-dimensional span of the b modes in an orthonormal basis. Other
modes are unrestricted. For V = (b₁†, −b₀†) as a row, normal ordering
gives

~~~text
T − S = [[ G₁₁, −G₁₀ ],
         [−G₀₁,  G₀₀ ]] ⊗ I − V†V.
~~~

The displayed scalar matrix has the trace and determinant of G.
The left side annihilates the N₂ = 0 sector on both sides, hence
T−S ≤ g Π(N₂ ≥ 1). Already W/0.08569 > 0.1593 is a lower bound on
the probability that these two modes are nonempty. Keeping γ gives
the [stronger nonempty bound](MINORS.md#bound-every-occupation)
above 0.226. All operator
bounds below can be read on finite number sectors and summed as
quadratic forms. Both T and S preserve N₂, and S ≥ f N₂.

## How much could multiple quanta explain?

Rotate the two rows to diagonalize G, changing the reference basis
by the conjugate unitary. In that basis b₀ = √g u and b₁ = √f v
for canonical annihilators u,v. At N₂ = n ≥ 1 let R be the row
(b₀,b₁), so T = R†R. The least bound T ≤ λS is the squared norm
of R S⁻¹ᐟ² on this sector. Compute it from R S⁻¹ R† on the sector
with one fewer quantum. On |k,m⟩, k+m = n−1, put A₀ = gk+fm.
This operator is diagonal with entries

~~~text
g(k+1)/(A₀+g) + f(m+1)/(A₀+f)
  = 1 + ngf/[(A₀+g)(A₀+f)]
  ≤ 1 + g/[g+(n−1)f].
~~~

The inequality uses A₀ ≥ (n−1)f. Thus T ≤ 2S for n = 1, and
T ≤ (1+τ)S for every n ≥ 2, with τ = 0.572 safely above
0.08569/(0.08569+0.06430). Spectator modes only tensor these
operators with identities.

## The success flag and the Bell reading

Write s₁ and t₁ for the expectations of S and T restricted to
N₂ = 1, **before** renormalizing. Set η = α(1+τ)−1 = 0.4261184
and δ = 2α−1 = 0.8144. Because η is positive, we can bound the
other sectors by η(L−s₁). Hence

~~~text
W ≤ α t₁ − s₁ + η(L−s₁) ≤ δ s₁ + η(L−s₁),
s₁ ≥ (W−ηL)/(δ−η) > 0.01420835.
~~~

The filter first selects N₂ = 1 without recording which mode.
On that branch use the success operator
`K = Σᵣ |r⟩ bᵣ Π(N₂ = 1) / √0.08569` and discard the remaining
field. The two-mode vacuum is common to the outputs. On this sector
S ≤ 0.08569, so K†K ≤ I. Counting the complementary outcome as
failure gives a physical trace-nonincreasing success map under this
mode-access assumption. Its probability is s₁/0.08569 > 0.1658.
For the [calculated source yield](../README.md) of about 0.0007337145
per prepared triple, the combined success exceeds 0.0001216 per
triple.

The successful Bell overlap is F = t₁/(2s₁). Since s₁ ≤ L and
W/L > η, the first inequality above implies

~~~text
2α F ≥ 1 + η + (W−ηL)/s₁ ≥ 1 + W/L,
F ≥ (1+W/L)/(2α) > 0.9452.
~~~

The guarantee concerns the retained reference and this heralded
preparation. A single seam has no demonstrated ability to implement
that coherent collector. Other modes may contain additional quanta.
The bound gives neither a count for the whole field nor a worst-case
fidelity for an arbitrary unknown input.

# Can the two ends use the same clock?

**In every steady colour preparation on this guide, 288 and 480 have identical single-letter probabilities, even in a specified colour basis.** With two successive readings their records can differ. One preparation gives a change of letter on 12/62 of trials at 288 and 8/62 at 480. After checking how often unlike letters meet, both recover exactly the same exchange angle.

[Exact checks](test_steady_frame.py) · [Steady comparisons](../row_26/steady_source.md) · [Turn detector](../row_26/contact_angles.md)

## 1 · The steady preparation

Use the [Level 4 guide](../row_26/six_radii.md) 288–291–290–481–483–480, numbered 0 to 5. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep its fixed exterior and equal charges. The preparations and detectors are supplied for a calculated follow-up. Each holder counts continuing records after release, including waits. A serves 12 and 34, B serves 01, 23 and 45. A turn with swap S acts by (I+iS)/(1+i) up to the common electric phase. Steady means repeating after F = BA without intervening observations.

Start before A. Use four letters of colour 1 and two of colour 2, the latter called markers. In the order of the two marker positions use

    pair    01 02 03 04 05   12 13 14 15 23 24 25   34 35 45
    v        1 −1  0  0  0 −1+i −i  0  0  2 −i  0 −1+i −1  1
    u        0  0  1  1  0   −1  0  0 −1  0  0 −1    1  0  0
    m± = (2v ± u)/√62.

The two columns have squared norms 14 and 6, opposite mirror parities and the same sweep eigenvalue −i. Reflection exchanges the preparations. Every comparison invariant under common colour rotations gives the same reading on both and on their equal mixture. To see why, let W remove one marker in all possible ways and sum the resulting amplitudes. Then Wv = 0 and u = W†(1,−1,−1,1,1,−1)ᵀ/2. The full collective lowering operator restricts to W on this stock. An invariant effect commutes with it by differentiation of the common colour rotations. Thus the effect has zero cross term between u and v. This remains true after A.

## 2a · A fixed colour changes the comparison

On fresh copies, stop just before either A or B. The six single-holder probabilities of colour 2 in the plus preparation have numerators (10,22,38,30,14,10) over 62. The minus preparation reverses this list. Hence a single record at 291 or 483 can distinguish them. A single end letter cannot.

The ends instead read their own colour immediately before and after B on a fresh copy, keeping every trial. In the plus preparation the rates of 1 then 2 are 9/62 at 288 and 5/62 at 480. Both see 2 then 1 with probability 3/62. The minus preparation interchanges the ends. Mixing the two preparations equally gives 7/62 for 1 then 2 at both ends. Absolute error below 2/62 per rate suffices to distinguish the two ends of the plus preparation. Reading the first letter disturbs that trial. No claim of uninterrupted monitoring is required.

### Check all five angles independently

On separate copies measure both incoming letters in the chosen basis. Let D be the probability they differ. In the two-reading experiment at one holder, let C be its probability of a change. For a single turn cos θ I + i sin θ S the first reading selects a definite local letter. Only the swapped amplitude reaches a different local outcome. Thus C = D sin²θ even for correlated inputs. The other contacts are disjoint.

| Plus preparation, numerators over 62 | 01 | 12 | 23 | 34 | 45 |
|---|---:|---:|---:|---:|---:|
| D | 24 | 34 | 36 | 34 | 16 |
| C | 12 | 17 | 18 | 17 | 8 |
| Odd rate | 6 | 20 | 26 | 20 | 6 |

The minus preparation reverses every row. All ratios C/D give 1/2, selecting π/4 on the branch (0,π/2). With absolute error ε < 16/62 per raw rate, the ratio error is at most 3ε/[2(16/62−ε)]. Changing only the selected turn to π/6 gives 1/4. Changing it to −π/4 gives 1/2 again.

A phase comparison resolves that ambiguity. Use the [ordered roles a,b and witnesses](../row_26/contact_angles.md) in the same edge order as the table. For their invariant detector z the incoming values are (1+i)(0,−8,−8,−8,0)/62 on both arms. Its two end signals vanish. Instead let P be a marker projector and take K = (Pₐ−P_b)/2. Measure the mean of K and, separately, of iKS by a supplied two-site phase comparison or local colour tomography. The latter compares the two relative phases ±i of unlike letters. For z = ⟨K+i(iKS)⟩ these incoming values are

    plus    (1+i) (6,−8, 4,−8,2)/62
    minus   (1+i) (2,−8,−4,−8,6)/62.

Since SKS = −K, the outgoing to incoming ratio is exp(−2iθ). All five ratios are −i on the guide and +i for the reversed turn. The controls change one visit on the same incoming preparation.

## Why the single end readings always agree

This part covers any sweep-stationary preparation of six three-colour holders. The [exact trace calculation](../row_26/spectrum_bound.md) separates the permutation representations by shape and reflection parity. For **every** pair of opposite-parity blocks, including different shapes, the test counts coincidences by the multiplicity of 2·32² in the polynomial with roots 32²(λ/μ+μ/λ), where λ, μ are unit sweep eigenvalues. The only coincidence is simple, between even shape (4,2) and odd shape (5,1). The two-marker representation consists of (6), (5,1) and (4,2). They are the constants, the zero-sum single-site amplitudes lifted by W†, and the kernel of W. Thus v and u exhibit exactly the coincident lines.

An observable at 0 commutes with permutations of the other five holders. By the symmetric-group branching rule, the two shapes restricted to these permutations have just (4,1) in common, once each. Between any two copies, the block of an endpoint observable therefore belongs to a one-dimensional space of maps. The marker projector P₀ gives a nonzero such map. Indeed take the signed cycle 01−02−13+23 in the kernel of W, and W† applied to the single-site difference 1−2. The P₀ matrix element between them is 2. But ⟨v|P₀|u⟩ = 0, so this particular matrix element vanishes for **every** such map, even across different colour copies.

The difference between the same one-site observable at 0 and 5 is odd under reflection. Only equal-phase, opposite-parity matrix elements could contribute in a steady input. The preceding zero eliminates them all. A leaves both ends untouched, so the conclusion holds at both record cuts. There is one more check on the interior. Moving the same observable to another holder just conjugates each block by the corresponding permutations. The proportionality factor for each pair of copies stays fixed. Directly,

    (⟨v|Pᵢ|u⟩)ᵢ = (1+i) (0,1,1,−1,−1,0),

and likewise for Av and Au. Consequently, for the same single-site effect everywhere, the three mirror differences (0 minus 5, 1 minus 4, 2 minus 3) must be **(0,d,d)** for some common d at both cuts. A two-reading effect spanning B also uses a neighbour and escapes that argument.

## 2b · What this fixes about time

Suppose an independent calibration supplies g, fixes the branch and gives θ = g(τₐ+τ_b)/2 for static durations. Equal angles then allow τᵢ = π/(4g) + (−1)ⁱ t with positive durations. **One common end-clock rule based only on the one-time local colour distribution** forces τ₀ = τ₅ and hence t = 0. The proof also works for a common clock rule using only mirrored, colour-invariant comparisons on steady inputs. Equality of clocks based on fixed-letter histories requires a separate check. The raw change counts here would even give a false difference if used as proxies for the angle. The calculation supplies neither a physical rate g nor a correspondence between an exchange turn and proper duration.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_steady_frame"
~~~

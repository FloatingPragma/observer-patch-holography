# What if the larger region retains every smaller colour class report?

**One common two-class register passes the conditional area inequality near the balanced preparation. Its triple response survives.** It fails a stronger test using all seven regions. A second allowed preparation also reverses the first inequality.

[Coefficients and controls](class_screen.json) · [Calculation](class_screen.py) · [Checks on all 42 singlet columns](test_class_screen.py) · [Total marks](overlap_cuts.md)

## 2a · The two sides use the same register

Use the [nested experiment](nested_screen.md) on GHI and BFA, Level 202 radius 3000, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Use its [named holders](nested_screen.json), fixed exterior, supplied preparations and continuing clocks including waits. These simulated follow-ups read fresh copies at the same sweep boundary. Group colours 0,1 into one class and 2 into another. Supply this axis. In every region allow its individual class projectors and all internal permutations, including comparisons between sites without a direct contact. Each smaller algebra is contained in the larger.

With k doublet positions the permutations can move between all patterns of those positions. Within one pattern their action is the permutation action on k doublets. By spin decomposition the algebra resolves multiplicities and the spin j, leaving a colour factor of dimension 2j+1. Equivalently it commutes with a common two-colour rotation and the class phase. There are six doublet positions globally. The exterior has 6−k and the same j because total spin is zero. The two spin indices pair maximally. The regional entropy splits into the logical entropy of the resolved blocks, including their probabilities, and the mean Z of ln(2j+1). This concerns the shared labels and readings. Arbitrary operations on the resolved blocks need not preserve the original nine-site singlet.

For k=0,1 the dimensions are 1,2. Two doublets give 3 or 1, three give 4 or 2. The larger dimension in either case corresponds to the fully symmetric doublets. On separate diagnostic copies read all names in the aligned basis. Let pₖ be the probability of k doublets, eₖ the joint probability of k doublets and all of them having one name. Only the symmetric part can contribute to eₖ, with chance 2/(k+1) within that part by rotation symmetry. Through three sites,

    Z = (p₁ + p₃ + 2e₃) ln 2 + (3/2) e₂ ln 3.

Each side can recover the score because every global word contains exactly three of each name. These frequencies estimate the symmetric sector weights. The two individual doublet names are not kept as separate labels of the logical register.

## What changes on the same source?

The symmetric ten splits into dimensions 1,2,3,4 by doublet count. An octet splits into 2,1,3,2, obtained by removing the symmetric and alternating pieces from the three-site decomposition and dividing the remainder between two equivalent octets. The determinant is one-dimensional. Rotation symmetry inside each original colour factor gives the following mean unresolved terms.

    D₁₀ = ln 2 + (3/10) ln 3,    D₈ = (ln 2)/2 + (3/8) ln 3,    D₁ = 0.

At fixed pair means the [two-bit switch reading](price_noise.md) w gives changes −2Δw/3 in each of the symmetric and alternating weights and 4Δw/3 in the octet weight. Thus **ΔZ = (3/10) ln(3) Δw**. The high-minus-low changes in nats are .00196619 for GHI and .00306970 for BFA. At the uniform triple the derivative of logical entropy is the opposite of the Z derivative, since the full entropy is stationary there. Every pair and single derivative still vanishes. Summing their derivatives cannot give this triple response.

## 2b · Two restrictions on turning Z into an area

Write 1,2,3 for the three sites in order. At the uniform reference the unresolved terms by size are

    Z₁ = (2/3) ln 2,    Z₁₂ = (4/9) ln 2 + (1/3) ln 3,
    Z₁₂₃ = (2/3) ln 2 + (1/3) ln 3.

Hence Z₁₂ + Z₂₃ − Z₂ − Z₁₂₃ = ln(27/16)/9 > .058. This stays positive across both tested lines through ±1/8, since only the triple changes and by less than .00154 from reference. For a counterexample prepare three alternating triples GHA, IBC, DEF and keep GI even, reporting the 2/3 success rate. GH began odd, excluding the symmetric triple. Projecting GI even preserves this exclusion and removes the alternating triple. The resulting octet gives **−ln(3)/8** for the margin with H in the middle. Exchanging G and H in this control keeps the launch up to sign and projects HI even. This gives the same negative margin for the connected H–G–I order. This control is a supplied preparation at a single stop.

Already at the reference the alternating sum of singles minus pairs plus triple is **(2/3) ln(4/3) > 0**. This violates [holographic monogamy](https://arxiv.org/abs/1107.2940) for the classical cut interpretation and excludes a common positive multiple of ordinary minimum cuts on a fixed undirected graph with nonnegative capacities. Indeed take minimizing cuts for 12,13,23. Label vertices by their three membership bits. Select the 110,101,011 classes as candidate cuts for 1,2,3 respectively and all nonzero classes as the candidate for 123. No edge crosses more new cuts than old ones, by Hamming distance. Minimizing these four costs proves the required nonpositive sign.

This last test requires **all seven regions**, including the possibly disconnected outer pair, to follow the same absolute minimum-cut rule. It does not exclude a test confined to connected balls, a derivative-only identification, or an independently surveyed proper area. No physical area or volume is inferred.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.class_screen` at repository root.

# The middle register with all three colours

**There are 20 sweep phases and 21 calibrated multiplets.** One phase has two different contact responses. The [table](full_branches.json) keeps them separate. For each row the branch probabilities B, two contact rates xy and score Q lie within 10⁻⁹ of their entries divided by 10⁹. This certifies the instrument model. Sampling and calibration errors in an application are separate.

[Certificate](full_branches.py) · [Direct full-colour replay](test_full_branches.py) · [First ten lines](branch_bounds.md)

## What the observers compare

Use the same [Level 4 release](shared_relays.md) on 291–290–481–483–480, with the supplied common exterior and the same four live visits, two per count. Allow the full three-colour support. At launch, 290,481,483 resolve the four projectors S,L,H,A of their isolated triple sweep T, with the right contact first. These are the symmetric, two mixed and alternating outcomes. The two repeats on separate copies give x,y on links 1 and 3. The [branch rule](patch_charge.md) assigns scores

    Q = I/2 − (S−A)/2 − (L−H)/(2√7).

For **every sweep-stationary input** the four expected odd indicators in order equal x,y,y,x and the expected Q equals (x+6y)/7. The table gives individual column probabilities for mixtures diagonal on the specified multiplets. For a general stationary input, coherence at the repeated phase can change B. In fact the compressed symmetric and alternating projectors each fail to commute with the compressed Q there. One cannot infer those branch probabilities from only the two diagonal populations. The mean Q identity still holds.

## Small verification

The operators use permutations only. The three-colour decomposition by permutation shape has (permutation dimension, colour multiplicity) equal to (1,21), (4,24), (5,15), (6,6), (5,3) on (5), (4,1), (3,2), (3,1,1), (2,2,1). These follow from the hook length and three-colour dimension formulas. The first ten lines are the [binary calibration](branch_bounds.md). Their alternating probability vanishes, and the fully symmetric line has only S. In the 30 words of population (2,2,1), the sum of transpositions J selects the last two shapes by its content sums 0 and −2. The exact projectors have ranks 6 and 5, so each occurs once here. S vanishes on the last shape.

Write F for the five-holder sweep. The checker verifies Gaussian integer matrices for 16F and 4T and checks the middle spectrum on the complement of S and A. To compute the mixed weights use

    L + H = I − S − A,     √7(L − H) = Re(4T) − 4(S−A).

In the dimension-six sector the code verifies an integer multiple of a rank-two projector P with FP = −P. Compress Q to P. Each compressed adjacent swap commutes with PQP. To choose and certify the rows, diagonalize the normal operator F + PQP restricted to the two new sectors, zero elsewhere. Only the double line changes, from −1 to −1+q. This is a calibration device. The release still uses F. Rows 12 and 13 (zero-based) have q near .340280859 and .659719141 respectively.

For each of eleven trial columns the exact squared residual gives relative norm below 10⁻¹¹. Candidate multipliers have mutual distances above .05 and magnitudes above .25. As in the [binary check](branch_bounds.md), this isolates eleven simple eigenlines. The other nineteen dimensions are zero. The projector probability error is below 10⁻¹¹/(.05−10⁻¹¹) < 3×10⁻¹⁰. Integer square root encloses √7. The check includes projection and rounding error, and verifies separation again after restoring the common −1. For Q on the first ten lines each binary x,y has rounding error at most .5 and projection error below .051 in table units by the binary .2 gap. The weighted mean adds at most 3/7 unit of rounding.

To prove each claimed mean identity subtract the candidate operators. The compression of each difference to P is zero. On each new sector the trace against F to powers 0 through 4 vanishes. These are five distinct phases per sector, so Vandermonde inversion gives zero at each simple line. The test repeats the ten-power version on the original binary block. These are small integer calculations using 4F with Gaussian integer entries. The direct comparison independently diagonalizes the full 243-dimensional sweep, splitting −1 by the contact combination, then applies the actual triple and repeat readers. Neither the decomposition nor the chosen reference identifies a gravitational stress.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_full_branches"
~~~

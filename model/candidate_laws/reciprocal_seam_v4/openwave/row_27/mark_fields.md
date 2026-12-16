# Equal paired ranges, unequal field returns

**Each of two senders in report 2388 sees a signed electric echo at write 2 for report 2372 and write 4 for 3673.** Both comparisons have the same scalar ratios and the same reconstructed range. At a second pair of senders both targets return at write 2. Fixed delays at individual stations cannot account for this difference.

[Calculation](mark_fields.py) · [Receipt](mark_fields.json) · [Independent area and mirror checks](test_mark_fields.py) · [Paired survey](../row_26/screen_area.md)

## 2a · What the marks can transmit

Use the [induced patch](../row_26/screen_patch.py) and [signed bookings](../row_26/screen_inputs.py) for Level 202 r3000, seed 2026120202, release 20261203-electric-seams-v1, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. The archived names and mutual contacts fix the registration. The scalar ratios are calculated comparisons. These electric trials are separate follow-ups on held copies at the same names. No simultaneous field and mobile matter evolution is used.

Order the three slots by ports (3,1,10) on even holders and (0,2,8) on odd ones, numbered from zero. The 1,177 marks are even. Use the honeycomb rotation on this patch. At each arrival take the next enrolled slot cyclically after the reverse slot. Walk all directed edges of the 16,581-holder component. With even-to-odd steps (1,0), (0,1), (−1,−1) the signed double area divided by six counts hexagons. This gives 5,085 bounded faces containing 7,900 hexagons, independently checked by flooding across missing seams. A bridge traversed in both directions cancels from the curl. No area or dynamics are assigned to the unknown exterior.

Use one [field step](../../../reciprocal_seam/SPEC.md#electric-seams) per continuing write. For seam by face incidence \(C\), diagonal area \(A\), send a signed outward incidence row \(u_i\) in **flux** at write zero. Half the difference of outward electric samples at j gives

\[
 k_1=u_j A^{-1}u_i^T/3,\qquad
 k_2=2k_1-u_j A^{-1}C^TC A^{-1}u_i^T/27 .
\]

For a local clock use the [signed mirror](port_clocks.md). At the target after each write add its outward reading times its row and one fixed fair sign to flux. Weight the home reading by launch and mirror signs independently and average. Linearity removes every common initial field. If the first transfer is \(k_t\), reciprocity gives the first home contrast \(k_t^2\) after \(2t\) writes. Extra turns require extra steps. The supplied instruments can do work. The direct four-write replay checks that the signal never excites the cut exterior.

At a holder with \(d\) distinct incident faces the local rows are consecutive differences around them, of rank \(d-1\). Positive area weighting preserves this rank in the prompt self Gram. Of the marked holders **51 have rank zero, 370 rank one and 756 rank two**. One mark, 1597149568, touches the unknown face. Its own slot 0 and slot 0 at 1597170242 use only bounded faces and give its three readings proportional to (2,−1,−1) and (1,0,−1), proving rank two independently of the exterior.

For each reference end scan every available slot against every available slot at all marks. The numbers of marks reached on the first write in [signed transverse order](../row_26/screen_counts.py) are (20,15), (10,21), (0,0), (0,20) for reports 0, 2388, 1631, 977. Of 11,778 bookings, including overlaps, 55, 34, 0, 0 respectively have both corresponding legs prompt on some slots. Missing ports are excluded.

## 2b · A second home tests the delay explanation

Pair the two sightings in increasing transverse order. The [receipt](mark_fields.json) lists all names. For example report 2388 sends from 1597158457 and 1597152313. Both legs in each row have the same signed count displacement \(v\), so their paired range squared in the survey calibration is \(v^Tv/2\).

| Home → target | Range² | Send, receive slots | First signed taps, in order | First home writes |
|---|---:|---|---|---|
| 2388 → 2372 | 4 | 1,2 | −1/6, 1/9 | 2,2 |
| 2388 → 3673 | 4 | 1,2 | 1/27, 1/81 | 4,4 |
| 2383 → 2372 | 1 | 2,2 | −1/6, −1/3 | 2,2 |
| 2383 → 3673 | 1 | 2,2 | −1/3, −1/3 | 2,2 |
| 2388 → 3677 | 1 | 1,2 | 1/6, 1/9 | 2,2 |
| 2388 → 4008 | 3 | 2,1 | 1/6, 2/297 | 2,4 |

The first two rows use identical scalar entry 4 at both lags. Against 3673 **every** slot pairing has zero prompt response on both legs. All eight marks in the first four rows have full local rank. The second launch 2383 uses the signed route ruler, with equal and opposite displacements to the targets. It is an additional comparison, outside the original reference columns. The last two rows control other paths. At 4008 the second mark has only rank one.

Suppose each home i has a constant positive duration \(c_i\) per write and a fixed delay \(b_i\). Allow a different response function \(f_i\) of range at each home, and an arbitrary fixed delay \(w_j\) per target. Then the onset obeys

\[
 c_i t_{ij}=b_i+w_j+f_i(\mathrm{range}_{ij}).
\]

Subtract the 2372 return from the 3673 return on either leg. The target delay difference must be both \(2c_{2388}\) and zero. This requires no synchronization. The test concerns exact discrete fronts. For equal clock rates a discrepancy below half a write on every onset cannot repair it. With unit controls absolute error below \(1/13122\) on each signed contrast separates the first four rows' leading terms from earlier zeros. Continuous sub-write delays and experimental gains would need independent bounds.

Thus identifying these fronts with a function of the scalar range needs more than a delay per station. Directional response, different paths through merged faces or another ruler remain possible. This comparison supplies no gravitational shift, proper clock calibration or unique spacetime interpretation.

Run from RER with

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.mark_fields"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_mark_fields"
~~~

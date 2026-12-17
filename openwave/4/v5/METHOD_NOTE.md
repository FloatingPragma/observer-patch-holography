# OW-04 · Colour retention and the last free comparison

**Scope**: One distinguishable excitation on the guarded v5 pair with a
fixed exterior, no intervening readout on the free arm and one terminal
comparison on each fresh copy. A visit is one joint record at F and A.
The input physics comes from the [registered release](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/SPEC.md#release-and-detection).
The [derivation of the selection probability](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/README.md) and
[offline arithmetic](DATA.md) precede the free comparison.

### From a source reading to a terminal reading

The early input at H after meeting T distinguishes delivery by T through H from a replacement by X. On the selected branch the order at F,A is 12. The two labels have equal charge, so the joint electric term contributes only a common phase. The swap $S$ is an involution. Its even and odd eigenspaces have phases 1 and $-i$ under $U=\exp[-i\pi(I-S)/4]$. Thus $U=aI+bS$ with $a=(1-i)/2$ and $b=(1+i)/2$. These are the two explicit inputs to [visit](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/Custody.lean#L16-L25).

In the namespace `ReciprocalSeamV5.Custody`,
[twice, shifted and periodic](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/Custody.lean#L27-L35) give $U^2=S$
and $U^4=I$. [conserved, retained and readings](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/Custody.lean#L36-L58)
give total probability one and A's four successive probabilities
0, ½, 1, ½ for **all** nonnegative stop counts. Swapping 1 for the
alternative positive colour 3 leaves the same two-order matrix.
The sharp label test is about that distinction. The proof does not
require permanent localization at F.

### Coherence before the final visit

Prepare identical copies. At an odd stop compare another free visit
against one with the order first recorded and its answer ignored.
Let $x,u,v,y$ be the amplitudes for 11,12,21,22 just before the last
visit, including the square root of the preparation probability.
The equal orders pass unchanged. The difference of the two mixed-order
probabilities after the visit is $2\mathrm{Im}(\bar u v)$.
[quadrature, copied and oddStop](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/Custody.lean#L59-L80) show that
the absolute difference is one on the successful coherent arm before
weighting and zero when the order was copied.

For a product input $xy=uv$. Hence
$2|\mathrm{Im}(\bar u v)|\le2|xy|\le|x|^2+|y|^2$.
Triangle inequality preserves the bound on finite mixtures. Thus
$W=|P_{21}-P_{12}|-P_{11}-P_{22}\le0$ for those inputs. See
[productBound and separable](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/Custody.lean#L81-L103).
All starts, including failures contributing zero, yield
$W=219/8192$ on the coherent arm. This distinguishes the inputs
to the last visit under the same detector calibration.

[stability](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/Custody.lean#L104) bounds changes of $W$ by four times
the maximum absolute error $\epsilon$ in a rate. A measured value above
$4\epsilon$ excludes the separable bound. To guarantee that separation
even with worst-case errors about the prediction requires
$\epsilon<219/65536$. The numerical tolerance in [the receipt](RECEIPT.json)
checks arithmetic only. No experimental noise distribution is assumed.

From the repository root check the proof and input attachment separately.

~~~sh
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v5/openwave/row_04/Custody.lean)
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/openwave/row_04
~~~

The [independent review](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/REVIEW.md) also recomputed all four-home
columns. The guide controls use a separate prepared tag and continuing
contact order. Restarting mid-period changes the schedule. A comparison
on the original pair uses a one-contact period and has no such offset.

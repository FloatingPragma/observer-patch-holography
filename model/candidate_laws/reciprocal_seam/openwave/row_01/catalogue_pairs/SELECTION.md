# Does phase consistency select the charge unit?

On [faces 2493645 and 2493646](README.md#what-the-observers-recorded),
stations 1433308452 and 1433306397 report −3 and 0. Their difference
fixes the signed gap. Reversing the products reverses the sign. For all
21 balanced pairs each score is zero or one signed gap, whatever common
offset both products carry. Retaining one local reading resolves that
ambiguity on this archive. Independently fixing the parent sum would
also suffice. The [electric producer](../../../coupled/electric_run.cpp#L100-L105)
checks the zero and whole assignment before either comparison.

## What remains consistent under a different assignment?

In raw units let the vacancy read 0, each colour 1, the double −3 and
the weak singles $u=-3x$, $l=-3(1-x)$ for real $x$. The double remains
the sum and the five single responses still sum to zero. On every
[write term](../../../../../experiments/joined_seam/replay.py#L57-L72)
and [full exchange](../../../electric.py#L30-L59), the gain at one end
equals the loss at the other. Translate the outward link by that gain.
Both observers keep $G=q-DE$ fixed, with $D$ the outward divergence.
Hence every such operation intertwines all local phases
$\exp(i\alpha\cdot G)$, as do its adjoint and compositions. Free face
steps preserve the same values since $DC=0$ for face boundary $C$.
This generalizes the [joint-sector calculation](../../../../../../paper/executable_observer_construction.tex#L1412-L1431).
It changes the electric rule as in the [producer control](../catalogue_echo/PRODUCER.md).

Consider the [return convention](../../../coupled/electric_audit.py#L38-L66)
on one lead. A port matrix entry $U_{ki}$ leaves a shift $q_k-q_i$.
With additive translations $T$ on an unrestricted flux register, put

$$
S_q=\sum_i |i\rangle\langle i|\otimes T(q_i),\qquad
\widetilde U=S_q(U\otimes I)S_q^\dagger.
$$

The $(k,i)$ block is exactly $U_{ki}T(q_k-q_i)$. On this one lead,
with no intermediate field evolution, conjugation preserves products,
inverses, chart signs and every group relation for **all** splits.
An inverse restores the starting flux. Different routes through a
network may leave different link records.

A driven transition that changes a stock's charge has another end.
The lead reports the opposite flux there. Keeping its Gauss value
requires the drive or another stock to supply the opposite charge
change. The one-lead formula alone supplies no such apparatus. An
isolated pulse conserving total stock charge would have to commute
with the charge matrix. For all [port pulses](../../../SPEC.md#L24)
this would require $u=l$ since some pulses mix the weak singles.

With a sharp opening and the link unread, the held probe's allowed
block transitions have shifts $0,u-l,l-u$. On a formed pair a shared
birth and return seam retains only the final weak label in its shift.
Separate seams distinguish both initial and final labels. These
partitions are identical for every unequal split. Equal halves collapse
them. A **signed half** survives this material test. At $x=-1/2$ the
shares are $-1/2,3/2$, also realized by the [compact circle](../determinant_loop/README.md#controls-on-the-same-group)
with weights $(2,3,-9)$. Its gap is −6, so the actual electric
differences separate it from the deployed assignment.

## Could the field itself impose a period?

Use [c4](../../../SPEC.md#L44) in the [regular Weyl representation](../../../../../../paper/executable_observer_construction.tex#L2339-L2356).
If $\exp(iT\,\xi\cdot E)$ were scalar for nonzero $T$, conjugation by
$\exp(it\Phi_f)$ would leave it unchanged. The Weyl relation multiplies
it by $\exp(i\kappa Tt(C^\top\xi)_f)$ for every real $t$. Thus
$C^\top\xi=0$. This excludes a period on directions coupled to a face.
It leaves gauge gradients and bridges unconstrained. The quadratic
electric phase difference $F_r(E)=h((E+r)^2-E^2)/(2\kappa)$ obeys
$F_r(E)+F_s(E+r)=F_{r+s}(E)$ for all real shifts.
The [five-setting phase study](../../row_12/response_selection/README.md)
needs a further constraint on which mixtures the detectors distinguish.

The [compact graph classification](../../../../../../Lean/Screen/SeamU1HolonomyClassification.lean#L51-L66)
leaves its physical coupling open. A single identified electric loop
with one determinant winding [would force integer shares](../determinant_loop/README.md#exact-implication).
Neither the chart identities nor this field calculation provides one.
The [selection review](../REVIEW_20261212.md#further-checks-of-independent-selection)
therefore still applies.

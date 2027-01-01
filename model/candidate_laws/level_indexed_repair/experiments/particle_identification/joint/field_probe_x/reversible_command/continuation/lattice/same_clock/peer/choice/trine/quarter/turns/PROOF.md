# What one paid step changes

**2a and 2b · [Experiment and controls](README.md).** The argument has three parts. The outlet records fix a binary question at each pair. The supplied writing code determines which question their product asks. Only the last interpretation as a complex phase invokes the [positive matrix hypothesis](../PROOF.md).

## A complete writing operation

Use the [same writer](../../device.py) at every pair with 11 directed issues. Load identical alternatives for the second sign and finish straight. Each pair starts its measurement with two facing members U and V, each holding one unit. All helpers have mask 7. Both outlets X and Y and the extra vacant payee of X start with mask 7 to prevent new pair pages. The [native layout](../../acquire.py) lists 16 distinct stations per cell, all 176 distinct between cells. Receiver names and every door are in the [archive](books.json.gz). Writers can distinguish the inputs. The exterior observers have no access to those private entries or tickets.

A detector grants two units to its chosen side. A prior call, if made, has already granted two to U and released service to settlement. In either case the first chosen member pays its partner and then its outlet with its own mask. The partner pays back after taking the union 7. The original sender pays a vacant helper. Both members are now at mask 7. The original mask at the outlet persists as a receipt.

For a called pair U has returned to its partner door. V faces Y. The detector still supplies its two units. If it chooses V the two payments go to Y and the vacant gate. If it chooses U the four payments are U to V and X, V to Y and X to its extra payee. These later payments carry 7. In either case X has the first sign. On an uncalled pair exactly one outlet has a receipt. Thus using X's first incoming mark whenever present, otherwise Y's first, recovers exactly one sign without knowing which groups were called. The X and Y naming convention here refers to outlets within a pair.

The [audit](read.py) checks these routes from both ends, with each of the two initial signs, two splits, prior call or none and two detector choices at each position. No edge leaves its assigned cell during these operations. Service between cells may interleave but cannot change a local answer. The same argument justifies combining the local calibration records to compute any enrollment. The assembled runs check this factorization independently through all retained stops. Earlier registers stay available. This is why applying a detector twice to a consumed pair cannot turn its answer again.

## The operation on the eight questions

All bit additions in this section are modulo two. In one pair let the first sign be $(-1)^z$ and the second $(-1)^{z+d}$, with split $d$. A detector choice $r$ reads exponent $z+rd$ until an earlier call replaces $r$ by zero. The product exponent is therefore the sum of the initial exponents plus a dot product against just the uncalled splits.

Take the split triple $v=(a,b,c)$ and product parity from the [earlier enrollment](../device.py). For each weighted ticket use all orientations of the eleven first signs with this parity equally. Equivalently use each of the four old orientations and eight independent fair signs, compensating their parity in one original sign. This supplies all $2^{10}$ orientations at the chosen parity. No choice of weights follows from repair here.

For logical question $s=(i,j,k)$, ask these three bits on the original pairs. Ask $(i+j,k)$ on each additional group. A group with splits $(p,q)$ contributes $s\cdot(p,p,q)$ before it is called. The detector operation itself never changes with the stop. Install two copies each of

$$
A=(b+c,a+c),\qquad B=(a+c,b+c).
$$

The four contributions cancel before any call. Calling a group deletes its contribution. For the [earlier permutation](../device.py) $R(a,b,c)=(a+b+c,c,a)$, A contributes $(I+R)v$ and B contributes $(I+R^{-1})v$ in three-bit form. Both together contribute $(I+R^2)v$. Thus the successive effective splits on ABAB are

$$
v,\quad Rv,\quad R^2v,\quad R^3v,\quad v.
$$

BABA traverses the inverse cycle. AA cancels. This applies to every ticket, including the additional T test. In particular all Z choices have $s=0$ and are unchanged separately at every pair. The full Z **histories** can still reveal which pairs were called. Only the selected signs are identical. Each individual sign and every proper subset remain uniformly distributed in the parity census.

To advance by two quarter turns with one call, the required difference is

$$
(I+R^2)v=(a+b,a+b,a+b).
$$

Hence both new splits must be $a+b$. Our earlier attempt used $(a+b,0)$, effecting $(a,b,c)\mapsto(b,a,c)$. It exchanges L and R and leaves M and N fixed. The eight questions agree with the desired half turn on both L poles because their two transverse M and N means agree. Both programs have exactly the same paid contacts after writing for the same detector and order. The [M and T tests](README.md#which-calibration-failed) separate them. In measured coordinates $(Z,X,Y)$ the faulty step has signs $(+,-,+)$, while the half turn has $(+,-,-)$. A unitary change of basis on a single complex qubit cannot implement the former since it reverses the sign of the product $XYZ$.

## A lower bound from the observed fractions

Consider any fixed scheme of the following kind. The settings select one member per pair. Always return the product and use the same choice for each setting at every stop. A call fixes the answer of fresh pairs to their predetermined side before the setting is selected. Require the complete table including T. We do not assume linear encoding for this bound.

Suppose a step consumes only one new pair. Every changed question must have selected the opposite member of that pair. On a common T ticket all these questions therefore flip on the **same event**, the two members having unequal signs. The positive L probability moves from 5/8 to 1/16, forcing this event to have probability at least 9/16. The positive N probability moves from 1/16 to 1/4. A flip makes exactly one of the two answers positive, so this same event has probability at most 5/16. Impossible. Independent errors of less than 1/16 on each quoted fraction still leave a strict separation. The second change also remains resolvable at that tolerance.

For each further step permute these transverse questions along the cycle. The same bound applies. After the last step the five sharp questions still have five different response columns. With $r$ uncalled binary pairs, at most $2^r$ different columns are available, requiring at least three. A sequence of $n$ such consecutive quarter turns thus needs at least $3+2n$ pairs. Eleven attain this for four turns. For one turn use two A auxiliaries and the rotated core $Rv$ in place of $v$. Before the call the extra contribution gives $Rv+(I+R)v=v$. Afterwards it gives $Rv$. This proves sufficiency of five by the disjoint-cell construction. No five-pair run is counted as another measurement.

## What an observer can distinguish

At any **fixed stage and code** an arbitrary exterior choice of members still gives a logical three-bit question. Each split is linear in $v$. Sum the corresponding linear forms over the selected, uncalled pairs. Every proper subset of signs is fair, so even an adaptive exterior inquiry reduces to processing a choice of logical question as in the [first-issue proof](../PROOF.md#what-can-reach-the-readers). This assumes the same exclusions on private books, fresh copies and external changes to unpaid doors. The audit checks all 2,048 selections separately for each code.

On the eight encoded settings, use the positive representation and equal-mixture premise of the earlier proof. The measured coordinate changes are quarter turns or half turns under the stated sequences. But an arbitrary exterior selection need not represent the **same logical question at different stages**. Always asking U on all auxiliary pairs retains a question about the original input. A freshly written M and an L signal after A disagree on that test. Even without that extra question, A followed by B sends L to R, in conflict with treating B as the inverse of A on every input history. A model of the whole apparatus needs the control history or equivalent memory.

This distinction is structural. Preselecting a specified set of members acts on the full set of questions by overwriting bits. Applying that same overwrite twice changes nothing further. If it represented the same turn on a source indistinguishable from a fresh rotated source for every such question, a second identical overwrite would have to act both as one turn and as two. The L and M readings distinguish those actions. That obstruction concerns this mechanism. It leaves other physical operations open.

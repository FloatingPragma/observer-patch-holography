# Six exchanges store stationary field work

Six pairs of neighbours each move one screening charge outward across their shared contact. **The field stores exactly $1/6$ of additional work on either energy convention.** Every comparison with the unshifted control keeps the same extra electric readings after any number of free counts. Reversing the exchanges recovers the work and removes the extra field. No exterior clamp or maintained drive is required.

Two [partial launches](pilot/NOTE.md) predict the total price on separate copies. A [coherent order comparison](beat/NOTE.md) recovers it from a phase, while [two local clocks](../../../../../row_27/catalogue_link/geometry/transfer/gain/NOTE.md) test the gain per record on this same preparation.

The [61-face test](../leak/NOTE.md) left static charge gradients as the possible confined fields. This comparison uses that sector. The outward electric readings change. The earlier cancellation of gain derivatives does not apply.

[Replay](read.py) · [Five preparations and measured controls](readings.json) · [Lean retention and price identities](Static.lean) · [Moving background test](test_static.py)

## What the owners compare

Use the [restored contacts](../NOTE.md) and all [39 neighbouring faces](../leak/halo.json) around the 61-face aperture. The acquisition comes from footprint 79044661257994, blocks 1485 and 1486 of release 20261203-electric-seams-v1, run level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Add 1553752000 to short addresses. The placements, exchanges and readings below are simulated follow-ups. The donors and their receiving neighbours read opposite ends of each shared seam.

The low preparation has lower stock 5 at **916 and 924**, colour stock 1 at their six neighbours and neutral upper 4 at 664 and 968. Leave the other contacts vacant. A shared setup uses 210 parked exchanges to rearrange the [earlier two-lower inventory](../../NOTE.md) into this placement. Its work is common and excluded from the comparison. It may leave a moving field. The two arms start with identical records.

In the high arm exchange each listed colour with the vacancy across the seam while propagation is parked. Then release both arms to the same continuing face counts.

| Centre | Donor | Receiver |
|---|---|---|
| 916 | 919 | 917 |
| 916 | 948 | 936 |
| 916 | 1048 | 1051 |
| 924 | 913 | 1042 |
| 924 | 918 | 1049 |
| 924 | 927 | 926 |

Each donor records an electric difference of **−1** directed towards its receiver. Each receiver records **+1** in the reverse direction. All other electric differences and every magnetic difference are zero. The outward sum from the two centres and their original six neighbours changes from zero to **−6**. The larger set including the receivers remains neutral. The lower stocks never move.

**A control can fail.** Omit the last exchange. At the 926 end of 926–927, the difference starts at zero and becomes $+1/9$ after one free count. With all six exchanges it starts at +1 and stays there. The replay obtains the control from the actual adjacent merged faces and their areas. The first nonzero control is distinguishable from zero for an absolute error in the difference below $1/9$.

## Why the field work is exact

Let $D$ sum outward electric readings, $C$ contain signed face columns and $S$ be the eight original charged owners. Set $p=-1$ on $S$ and zero elsewhere. The exchanges give precisely $g=D^Tp$, a unit step on each of the six outward contacts. The seam 918–919 is internal and gets no step. Every touched face closes, including faces across the old aperture. The replay checks $C^Tg=0$ on the actual columns. The [free step](../../../../../../SPEC.md#electric-seams) fixes $(g,0)$ exactly.

The [Lean identity](Static.lean) therefore applies to every common background $z$ and count $n$. With $F$ the free step,
$$
 F^n(z+(g,0))=F^nz+(g,0).
$$
The two arms have identical transverse histories, even if the shared setup radiated. Subtracting the six exchanges in reverse order returns every tag and cancels the difference at that appointment. Each end must still have its release stock. This is the registered free field interval with no further material exchanges.

The cross term with the common electric record is measured directly, $E^Tg=p^TDE=0$, since the original eight charges sum to zero. The magnetic pairing vanishes by closure. Thus the difference of quadratic work is $g^Tg/36=6/36$. The [additive generator](../../../stress/total/retained/ledger/pump/clock/NOTE.md) acts by the identity multiplier at zero frequency and the mixed term annihilates $g$. It gives exactly the same difference. A common field need only satisfy the initial charge constraint. With a static low reference potential −1 on the two centres and zero elsewhere, the separate prices are $1/6$ and $1/3$. Those separate values assume the quiet reference. The booked setup establishes the difference without assuming that reference.

A common factor $t$ on electric and inverse-area coefficients changes the work to $t/6$ at fixed bracket and clock. With the quiet static reference the derivative for each of the six individual electric coefficients is $1/36$. Every other individual derivative vanishes. Indeed the two stationary fields are gradients with disjoint inner and added supports. The [stationary price identity](../../NOTE.md) then gives the result. The individual derivative claim requires control of the common transverse mean. Physical strain, the apparatus and material stresses still need their own measurements or bounds. These field units do not specify a gravitational coupling.

## Which placements were possible?

For the earlier thirteen owners, constrain all charges outside them to zero. The [185 static stars](../leak/NOTE.md) span the real compact field space. Mapping their coefficients to the outside charges gives rank 180 modulo 1000003 and five zero columns, so its real kernel consists exactly of the stars at 664, 666, 667, 688 and 996. None of the 36,036 choices of two lowers and six colours on the thirteen owners belongs to the resulting charge image. The replay checks an integer basis of left constraints. This explains the change of placement.

For the wider comparison take two disjoint trivalent stars whose centres and six leaves all admit compact unit potentials. Require their entire outgoing cut to consist of disjoint colour-to-vacancy exchanges. Among 105 eligible centres and 5,155 disjoint pairs exactly five pairs qualify. Only 916 and 924 use all six colours. The others each store $5/36$ with five exchanges, including the nearby pair 1005 and 1021. This classification covers this one-layer expansion of the two stars. Other integer potentials and rearrangements remain possible.

Run from RER. Omit the Collider option for the saved acquisition.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.transfer.support.static
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -W error -m "$m.read" --collider ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Static.lean")
~~~

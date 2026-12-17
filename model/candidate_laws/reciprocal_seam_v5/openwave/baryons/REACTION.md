# Which price survives a change of inventory?

**A strict birth fixes a transfer calibration. Even comparing different
neutral inventories leaves the split between a charged nine and its
companion undetermined.** The obstruction is exact for additive prices
counted with the same exposure on the complete neutral apparatus.

[Calculation](reaction.py) · [Receipt](reaction.json) ·
[Exact rank and replay](test_reaction.py) · [Companion test](REJOIN.md)

## 2a · One reaction calibrates a different encounter

Use the last four [admitted homes](GUIDE.md) 1557806848, 1557806851,
1557806850, 1557806862. They share the [seven receivers' records](../world/README.md)
of Level 202 v5 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The archive supplies addresses and contact ranks 4,5,43. These are
new simulations with supplied isolation and matched release counts,
including waits. Hold all faces and outside contacts fixed.

On the last link start either 54 or 60, field zero, with incoming
field +3 from three parked positives along the guide and zero right
exterior. After the [primary](../../SPEC.md#primary) and one continuing
contact, ask whether the right holder has 5. The rates are
$p=.499698076$ and $a=.526509806$. The strict 60 offer produces the
antisymmetric 45/54 combination with its link on either collar receipt.
An additional unread link record after the offer reduces $a$ to ½.
Reversing the [two-rate calibration](../action/README.md) to this
orientation gives, on the short branch,

$$
r=(a-1/2)/p,\qquad
g=\frac{\arcsin\sqrt{p(1+r^2)}}{\sqrt{1+r^2}},\qquad
\chi=2gr/9.
$$

These recover $g=\pi/4$ on the exchange term $I-S$ and $\chi=1/108$
on the sum of squared link readings in integer thirds, in radians per
matched contact. The [electric work convention](../../SPEC.md#electric-work)
is six times the latter phase price. There is no accounting here for
the full supply that pays for the primary.

On the four homes use zero exterior and equal coherent amplitudes
of $A=4444$ and $B=(123)_{\rm antisymmetric}5$ with the normalized
alternating triple. Include the cumulative cuts, respectively
$(0,0,0)$ and $(1,2,3)$. Each term gives the same primary load tape.
Release all three contacts in order. The first two act on B by odd
exchange with price $2g+14\chi$ each. At the third contact the last
cut can change from 3 to −1. The two diagonal electric prices are
$14\chi,6\chi$. The amplitude to return to B is therefore

$$
z=e^{-i(5g+38\chi)}[\cos w-i(4\chi/w)\sin w],
\qquad w=\sqrt{g^2+(4\chi)^2}.
$$

A stays unchanged. The last holder's positive frequency
$(1-|z|^2)/2=.249880716$ agrees with the full v5 release to
$10^{-12}$. This is a held charge prediction. A mixture gives the
same sharp result.

## Which additional comparison could help?

Grant a supplementary calibrated **joint** projector on both the words
and their links, onto $(A+uB)/\sqrt2$ for $u=1,-1,i,-i$. All rates
are per attempt. The two differences of opposite ports recover
$\Re z=-.266537$ and $\Im z=.655131$. Copying the first link at
launch erases both. Adding hypothetical offsets $+s,-s$ per count
to labels 4,5 multiplies $z$ relative to A by $e^{15is}$. With
$s=\pi/15$ both contrasts reverse, even though all sharp terminal
rates agree. Errors below .01 per port would easily resolve this.
This tests what a coherent reference could distinguish, modulo turns.
The registered sharp reader supplies no such projector.

## 2b · Exact limit of a common price

Let $e_i$ count label $i$. Among all 49 primary inputs the only
nonzero inventory change is $e_4+e_5-e_0-e_6$. Free exchanges preserve
inventory. Hence even a perfect price for the strict transition would
leave the opposite shifts above unconstrained. Its actual load reports
also distinguish a 60 input from 54.

Grant **every** inventory comparison at fixed size, total load and
total charge, including comparisons not available from these reports.
The three additional independent directions are
$e_2-e_1$, $e_3-e_1$ and $e_1+e_2+e_3+e_5-4e_4$.
The four-home test is minimal for changing the number of lowers
among neutral all-single inputs. Each 5 requires three positives.
All eleven neutral four-single inventories together span the three
contrast directions. The four directions including the strict
reaction have rank four. Their common nullspace on the seven prices
is exactly

$$
\delta c_i=\alpha+\beta\,\mathrm{load}_i+\xi q_i .
$$

Even varying size and load cannot remove the $\xi q_i$ term on a
closed neutral apparatus. It sums to **zero** at every common
exposure, including on the coherent quartet and any balanced reference.
On the nine alone N minus P changes by $-3\xi$ per comparison.
This is a freedom in assigning parts of a measured total. It does
not alter the [registered generator](../../SPEC.md#release-and-detection).
See the [earlier fixed-inventory control](../../../reciprocal_seam_v4/openwave/row_15/companion_gap.md).
An independent phase or work standard for a net charge relative to
its supplier, or a verified differential exposure to the full local
price, would have to constrain this direction. The records establish
neither such a coupling nor a proper duration, binding or a rest mass.

Replay from RER with
`python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.baryons.reaction`.

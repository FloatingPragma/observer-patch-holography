# Can two installed weak triplets support a separately addressable doublet?

The specified port response contains a weak triplet. Every ordinary tensor product of these triplets has integer total weak isospin. There is nevertheless a precise way a pair **could support two separately addressable weak doublets**. It requires a measured coherent filter on the pair and a differential pulse that acts within its retained space. Neither operation has been established on a travelling Level 202 excitation. [Installed weak action](INSTALLED.md) · [Ordinary actuation control](../../photon/gateways/actuation/README.md)

### Three product preparations can identify the filter

Independently calibrate two three-dimensional triplets with the same oriented weak axes and the action of the 60 proper cell turns on both. Let $P$ retain their total isospin 0 and 1, with dimensions one and three. The other five states have total isospin 2. The two-site spin-one projector also appears in the AKLT construction. Here the group acts on **weak isospin**. Its identification with physical spatial spin is a separate experiment. [Spin-one bond projector](https://www2.physik.uni-muenchen.de/lehre/vorlesungen/sose_20/tensor_networks_20/skript/06-lecture-MPS-IV-TranslationallyInvariantStatesAKLT.pdf)

Prepare $|+,+\rangle,|+,0\rangle,|+,-\rangle$ using the three weights $+1,0,-1$. Average each preparation uniformly over simultaneous turns at the two sites. Count successes per original enrollment, including all exits, on one fixed selector with effect $0\le E\le I$. Its three mean acceptance probabilities $u,v,w$ should be **$0,1/2,5/6$**. This test requires independent product preparation, a common nine-dimensional input space and a detector whose operation is independent of the settings used to prepare the input.

On this product the finite group acts as the three inequivalent irreducibles of dimensions 1, 3 and 5. Averaging conjugates of $E$ therefore gives one number $e_j$ per sector. The input sector probabilities give $e_2=u$, $e_1=2v-u$, $e_0=3w-3v+u$. As $E^2\le E$,

$$
\lVert E-P\rVert_{\rm HS}^2\le\operatorname{tr}(P)+\operatorname{tr}(E)-2\operatorname{tr}(EP)
=4-3w-3v+7u .
$$

The ideal counts force the **original** effect to equal $P$, even for a detector with direction-dependent errors. Simultaneous lower bounds on $v,w$ and an upper bound on $u$ give a finite-error bound. Nonzero counts alone do not show what state survived.

**Four output checks.** With exact $E=P$, independently analyze the successful outputs for product inputs $|+,0\rangle,|0,-\rangle,|+,-\rangle,|+_x,-_x\rangle$. Verify the full normalized pure state $P|v\rangle/\|P|v\rangle\|$ on each. These projected vectors span the retained space. The fourth overlaps all the others. An isometry for the successful channel on that space maps each tested vector to itself times an environment state. Preservation of their nonzero inner products makes the four environment states equal. Consequently the success operation is $\rho\mapsto P\rho P$ on all inputs. An outside record of which component survived would spoil the purity test. On a different paid signed-target preparation an exterior observer retained exactly such an order record even when the receiving observer was blind. [Signed-target records](../../matter/spin/signed_order/README.md)

### Which weak action must the target carry?

Write the installed triplet generators at the two sites as $J_1,J_2$. On the retained space form
$$
T=P(J_1+J_2)P,\qquad D=\sqrt{3/8}\,P(J_1-J_2)P,\qquad A=(T+D)/2,\quad B=(T-D)/2 .
$$

$T$ rotates the original singlet and triplet. The unscaled differential $z$ generator connects their zero-weight states with amplitude $\sqrt{8/3}$. The normalized $D_i$ exchanges the singlet with the corresponding Cartesian triplet. This gives two commuting angular momentum algebras $A,B$, each with $A_i^2=B_i^2=P/4$ and a raising operator of square zero. An independently addressed $2\pi$ turn of either factor gives $-P$ on the retained space. The same turn on both gives $+P$. A measured weak coupling to one factor would therefore supply a doublet even though the **diagonal** coupling to both still gives only integer isospin.

A final filter after an unconstrained pulse is experimentally distinguishable from the required constrained dynamics. Start from $(|+,0\rangle-|0,+\rangle)/\sqrt2$. The unscaled differential $z$ pulse through angle $\theta$ gives survival $\cos^2\theta$ when followed by $P$. The compressed generator annihilates the preparation and gives survival one. At $\pi/2$ the predictions are zero and one. A verified projector by itself supplies neither the confinement during the pulse nor the separate coupling of a released excitation. Hypercharge, chirality, spatial spin and the family spectrum remain independent readings. [Exact pair calculation and installed generators](pair.py) · [Current comparison that needs the weak doublet](LEPTON.md)

Run `python3 -IB pair.py` in the repository Python environment to check the installed triplet basis, the 60 turns, the exact coupled-space identities and the four output preparations.

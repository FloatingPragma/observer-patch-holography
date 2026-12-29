# One calibrated gauge turn can select the ordinary charged spectrum

After the [five-roster count](../README.md), observers need one way to distinguish the ordinary spectrum from all four sextet alternatives. They can qualify a gauge operation using **the same colour–weak multiplet that supplied the multiplicity test**. This avoids using an already identified electron as the electric-charge standard.

Write $z=\exp(2\pi i/3)$. Enroll one physical gauge command $g$, matched against the idle path, in the same $S(U(3)\times U(2))$ action on the qualified matter sectors. On the selected triplet doublet $Q$ measure the complex relative amplitude on a full-support preparation. If its calibrated value is $z$ with unit visibility, $g$ acts as $zI$ on the entire carrier. For a unitary, a convex average of unit-circle eigenvalues reaches that boundary point only when every occupied eigenspace has that phase. The reference and external motion must be recombined, with phase and gain independently calibrated.

**Why the command is transferable.** On the cover write $Q(C,W,s)=s\,C\otimes W$. Its kernel consists precisely of the six scalar triples $C=z^aI$, $W=(-1)^bI$, $s=z^{-a}(-1)^b$. This is the diagonal subgroup removed in the specified quotient. Thus $Q$ is faithful. The group element acting as $zI$ is necessarily the class of $(zI_3,I_2,1)$. On any irrep of colour triality $t$ it acts as $z^t I$. This conclusion uses the measured scalar on the whole Q carrier. It assumes neither a choice of gauge for the other reps nor a previously named colour-free electric sweep. For instance a physically implemented commutator of a fundamental colour clock and cyclic shift could give this command. [Comparison with the electron-standard sweep](../../../../../../openwave/charge/determinant_sweep/README.md)

**The decisive port.** Apply $I,g,g^2$ along three coherent alternatives to *one independently enrolled active left Weyl probe*. Set the relative combining phases to $1,z,z^2$ and count the chosen output against every enrollment. Its operator is
$$
B=(I+zg+z^2g^2)/3 .
$$
It passes triality $-1$ with unit probability and annihilates trialities $0,+1$. This is a spectral projector, so on a mixture or superposition its success probability is the population of the opposite-triality sector. Every left Weyl particle in each sextet alternative has triality zero or $+1$. **One certified positive excess therefore selects the ordinary three-generation charged roster** if the other premises of the count hold. In that roster the opposite-triality components are precisely the six coloured weak singlets. Losing sensitivity to that sector can produce a null even for the ordinary roster. The ordinary antiparticle of a $+1$ triality field also has opposite triality; an unqualified particle/antiparticle preparation could pass in every rival.

### How accurate must the first calibration be?

Suppose the calibration uses the uniform carrier ensemble and gives $\mathrm{Re}(\bar z\,\mathrm{Tr}\,Q(g)/6)\ge1-\epsilon$. Then $\|Q(g)-zI\|_{\rm op}\le\|Q(g)-zI\|_{\rm F}\le\delta=\sqrt{12\epsilon}$. Tensoring $k$ unitary factors gives a deviation of at most $k\delta$ from their product phase by a telescoping sum. Complex conjugation preserves the bound.

Every charged sector in the rivals is contained in one of the following powers of Q, restricted to the indicated subspace. Counting the abelian factor $s$ is important.

| Rival field | Realization on the gauge carrier | Ideal phase |
| --- | --- | --- |
| $(3,2)_{1/6}$ | $Q$ | $z$ |
| $(\bar6,1)_{-1/3}$ | Two $\bar Q$ factors, symmetric colour and weak singlet | $z$ |
| $(3,1)_{2/3}$ | Four $Q$ factors, using a colour determinant in three and a four-doublet weak singlet | $z$ |
| $(1,2)_{-1/2}$ | Three $\bar Q$ factors, with colour determinant and a weak doublet | $1$ |
| $(1,1)_{\pm1}$ | $\det Q$ or its conjugate | $1$ |

Neutral singlets are unchanged. For either ideal phase $u=1,z$, the polynomial giving $B$ vanishes; for a unitary $V$, $\|B(V)-B(u)\|\le \|V-uI\|$ by the same telescoping bound. The maximum probability in the selected port in **any rival** is therefore at most $\min(1,36\delta^2)=\min(1,432\epsilon)$. The ordinary conjugate triplets occur in $Q^{\otimes2}$ or $\bar Q^{\otimes4}$; on a pure probe in either the success probability is at least $\max(0,1-4\delta)^2$.

For $\epsilon=10^{-4}$ a calibrated lower success limit above **4.32%**, after allowing apparatus leakage, excludes all the rivals. The bound improves to **1.08%** for an independently certified group commutator: the abelian phase is then unity on the cover. Both rival coloured weak singlets embed in the colour and weak action on $\bar Q^{\otimes2}$, the charged colourless singlets have trivial response, and the largest tensor degree required is three. An idle control, both orders of the commands, a separately measured bright phase, losses included in the denominator, and a check on common path phases qualify the comparison. [Exact algebra and false-positive controls](centre.py)

A single selected colour vector is insufficient. The noncentral colour command $\mathrm{diag}(z,\bar z,1)$ returns the desired phase perfectly on the first vector and sends the second through the decisive port even in the *same* triplet. A detector that reads only the ordering of completed repairs is also missing the relative phase. The [ordinary source-order experiment](ORDERS.md) tests that distinction on native receipts. Qualifying a physical common gauge command, a full-support carrier readout, and the chiral enrollment of the other probe remains open on Level 202.

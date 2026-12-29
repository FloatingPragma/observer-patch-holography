# When does the gauge theory require three ordinary lepton assignments?

Three ordinary quark families can force a **net three colourless weak doublets of hypercharge −½ and three colourless weak singlets of hypercharge +1**, without putting those leptons on a menu of allowed fields. A left-handed singlet with charge +1 describes the conjugate of a right-handed field of charge −1. “Net three” counts each representation minus its conjugate. The equations permit additional conjugate pairs and do not fix any mass or pairing.

A [second counting theorem](RUNNING.md) replaces the charge ceiling and the colour running with two quantitative bounds on electroweak coupling slopes. Those bounds fix the exact charged content of the integer-charge sector, including possible conjugate pairs. An [absolute-charge test](SUPPORT.md) instead targets the ceiling directly and replays every enrolled three-arm science word.

A [calculation without a quark-family input](flavour/README.md) replaces that input with a three-state multiplicity measurement and bounds on all three gauge couplings. It enumerates every allowed charged roster and identifies the colour observation that selects the ordinary one.

### Premises at one common scale

Use finite-dimensional unitary representations of the effective group $S(U(3)\times U(2))$, with $Q=T_3+Y$ in units of the elementary charge. Count active left Weyl fields above the symmetry-breaking and relevant mass thresholds in a four-dimensional gauge theory. The matter census saturates the indicated anomaly sums; uncounted sectors or anomaly inflow are outside this implication.

* The sector of fractional electric charge consists of three ordinary quark families, each $(3,2)_{1/6},(\bar3,1)_{-2/3},(\bar3,1)_{1/3}$. Additional vectorlike fractional pairs are allowed.
* Every electric component of every remaining active Weyl multiplet has $|Q|\le1$. This is an inclusive bound on the active **integer-charge** sector, including coloured components. A census restricted to isolated colourless composite products is insufficient.
* The mixed weak–hypercharge, colour–hypercharge and gravitational–hypercharge anomalies cancel. Cubic hypercharge cancellation can replace the gravitational condition here.
* The weak and colour **one-loop coefficients** are both positive in the convention $\beta(g)=-b\,g^3/(16\pi^2)+\cdots$. We give the count with one complex colourless Higgs doublet. Additional scalar matter only tightens the bounds. One measured coupling at one energy would not determine either coefficient.

These are hypotheses about the effective fields that observers would infer. Neither the port commutant nor the existing Level 202 product receipts establish this common-scale census, charge ceiling and running. The earlier [exterior-multiplicity theorem](../../../../../../../code/a5_closure/chiral_multiplicity/README.md) establishes the signed count inside a specific matter menu.

### Count the doublets

For colour triality $t$, weak isospin $j$, and hypercharge $Y$, the central quotient requires $2t+3(2j)+6Y=0\bmod 6$. Each $T_3$ eigenvalue differs from $j$ by an integer. Thus $Q=-t/3\bmod1$, and the integer-charge sector has triality zero. Its charges run in unit steps from $Y-j$ to $Y+j$. The ceiling leaves singlets with $Y=0,\pm1$, doublets with $Y=\pm1/2$, and triplets with $Y=0$.

Let $N_-$ and $N_+$ count the two kinds of doublet, weighted by colour dimension, and let $T$ count the triplets with the same weighting. The quarks give weak–hypercharge anomaly $3/4$ in fundamental-index-$1/2$ units. Weak anomaly cancellation and positive one-loop running give
$$
N_- - N_+ = 3,\qquad
0 < b_2 \le \frac{22}{3}-\frac{9+N_-+N_++4T}{3}-\frac16 .
$$
Consequently $N_++2T\le4$, $N_-\le7$, $N_+\le4$ and $T\le2$. The smallest nontrivial triality-zero colour representation has dimension eight. It fits in none of these three counts. Every extra integer-charge doublet and triplet is colourless. Dropping the Higgs altogether gives the same integer bound because $N_-+N_++4T$ is odd.

### Count the singlets

The three quark families alone give $b_3=7$ and zero colour–hypercharge anomaly. Positive running leaves strictly less than $21/2$ in total Weyl colour Dynkin index for the integer-charge sector. Only weak singlets in it can carry colour. Their positive- and negative-charge index sums must match, hence each is strictly below $21/4$. The only nonsinglet triality-zero colour representation below that index is the real octet, of index 3. There are equal numbers of positively and negatively charged octets, at most one of each.

For completeness, the $SU(3)$ irrep $(p,q)$ has dimension $(p+1)(q+1)(p+q+2)/2$, Casimir $(p^2+pq+q^2+3p+3q)/3$ and index equal to dimension times Casimir divided by eight. Both increase in either highest weight. At $(4,0)$ and $(0,4)$ the dimension exceeds eight and the index exceeds $21/4$. Checking the remaining square $0\le p,q\le3$ at $p-q=0\bmod3$ establishes both cutoffs. [Exact enumeration and boundary checks](check.py)

The quarks give zero gravitational–hypercharge anomaly. The integer-charge doublets contribute $N_+-N_-=-3$, the triplets contribute zero, and the octets cancel in opposite pairs. The colourless singlets must therefore supply **three more $Y=+1$ than $Y=-1$**. Alternatively the quarks give $-9/4$ to the cubic anomaly and the doublets give $-3/4$, with the identical conclusion. These traces depend only on the fractional sector's anomaly sums and lower bounds on its two running costs. Vectorlike fractional pairs leave the sums fixed and spend some of the budget.

### Which observer reading changes the conclusion?

An [explicit alternative](../../joint/weak_weights/colour_blind/README.md) keeps the three quark families, the same gauge group, the anomaly cancellations and both running signs. Its charged colour octet can reproduce the four ideal neutral-current rates of the proposed negative lepton probe. It also predicts integer-charge components of magnitude two and three. An independent measurement of the integer-charge support could separate these spectra. The [three paid catchers](../../../../openwave/charge/three_arm/README.md) resolved three local residue readings. Their charge calibration repeats modulo three. The orders $(-1,0,+1)$ and $(+2,-3,+1)$ have identical residues and equal total charge. Those records cannot give the needed absolute ceiling.

The installed port adjacency has a faithful band of dimension three. Connecting it to the fractional matter sector requires evidence that the measured matter channels occupy and exhaust that band. [Family band and its physical premises](../../../../../../../code/a5_closure/chiral_multiplicity/README.md)

The conclusion predicts a chiral imbalance in the observer's reconstructed weak and electric responses if the premises hold. A detector must resolve handedness and account for loss, occupation and thresholds to measure this imbalance. Even on that domain, three equal masses and three unequal masses are both possible. Identifying an actual electron requires the negative member on an enrolled freely propagating excitation with the lightest charged-lepton rest mass. A family count alone gives no mass ordering.

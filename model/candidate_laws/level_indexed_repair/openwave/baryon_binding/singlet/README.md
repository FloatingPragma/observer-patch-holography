# Which three-colour correlations distinguish a quantum measurement?

**Observers 5, 9 and 13 reproduced all 216 joint probabilities of a proposed colour-singlet test with two independently prepared emitters apiece.** They could tell the difference by asking the first question again. Each recovered their first answer on **108 of 108 individual repeats** per priority. A sharp measurement of the same quantum system in the intervening Fourier basis predicts recovery with probability **1/3**. [Experiment plan](PLAN.md) · [Observer counts](readings.json) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=colour-singlet)

### What the observers receive

On a complete Level 0 sphere, 5, 9 and 13 have disjoint sets of three working neighbours. One serves as a pilot. The other two have their initial door phases set by paid turns. Each receiver chooses one science emitter. It reads that emitter’s payment among three pilot payments and records how many pilots preceded it, from zero to two. Each window opens and closes on the receiver’s own admission marks, four receipts apart. The records permit bilateral checks on every transfer. Funding, the fixed contacts, the source ensemble and the choices are supplied apparatus. [Acquisition](acquire.py) · [Receipt books](books.json.gz) · [Cold reader](read.py)

Independently permute slots 0, 1 and 2 across the three observers for each emitter family. Enumerate all 36 equally weighted preparations and all eight local setting combinations. With three equal settings each permutation appears six times. With two equal settings the two corresponding answers always differ, and each allowed triple appears twice. These are exactly the computational/Fourier probabilities for the antisymmetric three-qutrit state. For two measurements in the same basis, two different answers fix the missing third colour. A Fourier measurement of that colour is uniform. The calculation works with either basis first. Adding a duplicate to the source made every same-setting trial report a collision. Reversing the service order and intake priority preserved every table.

After three sharp first-basis measurements the conditional state is a product of the three observed basis vectors. An intervening sharp Fourier measurement makes each local final first-basis answer uniform. The native emitters retained both assigned slots, including through two continuing changes of setting. This separates the instruments even though every original setting table agrees.

### What two calibrated bases would prove

Suppose three addressed degrees of freedom carry the fundamental colour representation, have a common colour frame transported to the junction, and realize the independently calibrated product effects on the same preparation. Write $S$ for the normalized alternating sum of the six permutation words in $(\mathbb C^3)^{\otimes3}$. Let $P$ select three different answers in the first basis, and $Q$ three different answers in a second common basis with change-of-basis matrix $U$. The overlap matrix between the two six-dimensional ranges has entries $B_{\pi\sigma}=\prod_i U_{\pi(i),\sigma(i)}$. The determinant vector lies in both ranges since $U^{\otimes3}S=(\det U)S$.

| Second basis | Singular values of the six-by-six overlap | Bound on singlet fraction |
|---|---|---|
| Three-point Fourier basis | $1,1/\sqrt3,0,0,0,0$ | $1-(e_P+e_Q)/(1-1/\sqrt3)$ |
| Proper 72° cell turn $R$ below | $1,1/2,1/2,1/2,1/2,1/4$ | $1-2(e_P+e_Q)$ |

Here $e_P,e_Q$ are upper bounds on collision probabilities including sampling and calibration errors. In each case the unit singular value is simple. Off the common determinant line, two projections with largest remaining overlap $s$ have $P+Q\le(1+s)I$. This follows by diagonalizing each pair of principal vectors, where the eigenvalues are $1\pm s_i$. Taking the expectation in any density operator gives the stated bound. The proof requires the same enrolled ensemble at both settings, complete outcomes, and the specified local effects. To interpret it as colour physics also identify what each physical probe measures. Sea quarks and gluons can share the colour of a nucleon. A pure three-factor singlet is one sufficient effective sector. [Exact finite check](witness.py) · [Installed port response](../../../PORTS.md)

There is a classical alternative for *any two* common bases on this test. Draw a uniform first permutation. Independently choose a relabelling of its three values whose one-value transition probabilities are $|U_{ij}|^2$; such a mixture exists for every doubly stochastic matrix. The two same-setting answers fix the missing value. The relabelling gives precisely the required conditional distribution of the other answer. The inverse relabelling gives the corresponding reverse comparison, since the second permutation is uniform independently of the relabelling. Calibration on the three first-basis standards alone leaves this alternative.

### A held comparison using two proper turns in the spatial triplet

**Chart correction.** The installed cell acts on the Cartesian triplet through its weak adjoint. The action on a proposed fundamental colour triplet conjugates the coefficients of the same port turns. Below, 2.309 refers to the spatial matrices. For the original settings the colour prediction is 1.191. Changing the herald and analyzer programs restores a 2.309 test in the colour chart. [Representation proof](representation/README.md) · [Corrected settings and the recorded comparison](successive_axes/README.md#which-cell-turn-would-test-colour)

In Cartesian coordinates for the installed icosahedron, put $\phi=(1+\sqrt5)/2$ and use
$$
 R=\tfrac12\begin{pmatrix}\phi-1&-\phi&1\\ \phi&1&\phi-1\\ -1&\phi-1&\phi\end{pmatrix},
 \qquad C(x,y,z)=(z,x,y).
$$
Both rotations preserve the oriented port incidence. Pick one outcome axis at each station, giving it value −1 and the other outcomes +1. After observer 13’s first-basis outcome $z$, the singlet predicts the antisymmetric pair on the $x,y$ plane. For their first settings 5 and 9 both test $x$. For their second settings they test $Ry$ and $CRz$ respectively. The latter axes have identical intensities on each original-basis standard and opposite relative signs of the first two components. For projected real axes $u,v$ on the herald plane the predicted correlation is
$$
 1-\|u\|^2-\|v\|^2+2(u_xv_y-u_yv_x)^2 .
$$

For the native comparison use the 18 preparations with second slots $f=k-z\bmod 3$ for $k=0,1,2$ (here $z$ is a slot index). Observer 13 closes a first-emitter window before any later switch. Read all four continuing choices at 5 and 9 for every trial, including the trials outside the herald. Select only on 13’s recorded slot 2, which retains two preparations per $k$. Score first-emitter slot 0 and second-emitter slot 1 negatively. Apply weights $((\phi-1)^2,\phi^2,1)/4$ to the three equally sized classes. **Those weights are a declared calibration applied to the published integer counts.** They match the one-site transition intensities for these settings. [Prior-herald acquisition](herald.py) · [Continuing receipts](herald.json.gz)

| Which observers switch? | Native, weighted | Coherent, calibrated |
|---|---:|---:|
| Neither | −1 | −1 |
| 5 only | $-\phi/4$ | $-\phi/4$ |
| 9 only | $-\phi/4$ | $-\phi/4$ |
| **Both, held comparison** | **$-\phi/2$** | **$+1/2$** |

With the both-switch term subtracted, the absolute four-correlation sum is **1** on the receipts and **$(7+\sqrt5)/4\simeq2.309$** on the coherent sector. A pair of fixed local response tables with setting-independent enrollment gives at most 2, including after a prior independent herald. In particular, once the first three correlations are known, **any** such local assignment has $E_{11}\le 1-\phi/2\simeq0.191$, irrespective of how its source weights are chosen. The coherent prediction exceeds this limit by about 0.309. Even if each of the four correlation estimates can err by $\eta$, the coherent contrast remains above 2 whenever $\eta<(\sqrt5-1)/16\simeq0.077$. An actual violation would require independent late choices, isolation of the responses and accounting for every outcome. The cell rotations provide available mathematical settings. The native switches in this control read prepared local emitters. The outstanding experiment is to implement the relative sign on an independently identified *common* target and reserve the both-switch reading again. Even a violation would still require flavour and binding evidence for OW-13. For a more extensive device-independent test of the abstract three-qutrit state, four binary settings at each station suffice under the hypotheses of the [supersinglet self-testing theorem](https://arxiv.org/abs/2508.15546).

**A one-observer calibration before the next three-site run.** At the same tagged target, prepare an equal-amplitude input on $x,y$ with the relative phase independently fixed. With $(x+y)/\sqrt2$, the negative-outcome probabilities for $Ry$ and $CRz$ are $(\phi-1)^2/8$ and $(\phi+1)^2/8$. Changing the input to $(x-y)/\sqrt2$ interchanges them. An incoherent half-and-half input gives $(\phi^2+1)/8$ on both. More generally the difference between the two probabilities is $\phi\,\mathrm{Re}\,\rho_{xy}+\mathrm{Re}\,\rho_{xz}$ in the common chart. An independent bound on third-level population controls the latter term by $|\rho_{xz}|\le\sqrt{\rho_{xx}\rho_{zz}}$. This is a local way to test the relative sign used by the reserved correlation. The initial three basis standards cannot see it. All these are prospective readings of the identified instrument.

Run `python3 -IBS read.py` on the archives. In the reference-law environment run `python3 -IB acquire.py`, `python3 -IB herald.py` and `python3 -IB witness.py` for the native reacquisitions and exact algebra.

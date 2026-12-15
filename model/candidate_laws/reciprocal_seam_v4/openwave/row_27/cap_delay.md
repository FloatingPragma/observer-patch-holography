# Can a mean echo supply both entropy responses?

**An affine conversion of the mean direct de Sitter chord time fails at every tested radius.** Reversing one direction allows the correct ratio at precisely one radius, with *shorter* echoes for both entropy drives. The raw aligned twelve-direction experiment fails for either orientation. These are tests of a proposed timing measurement. No optical travel time is supplied by the colour measurements.

[Calculation](cap_delay.py) · [Predictions](cap_delay.json) · [Independent checks](test_cap_delay.py) · [Sector targets](../row_26/common_area.md) · [Drives](../row_26/two_units.md)

## 2a · The two comparisons

Consider GHI and the complementary six observers, or BFA and its complement, at the end of an unmonitored five-write sweep on the [same reference](../row_26/nested_screen.md). Supply the two spin-coherent direction measurements in a common frame. Their raw angular separation is θ. Write \(s=(1-\cos\theta)/2\). For independent uniform rolls of the frames with directions transformed back, the spin singlet gives conditional density \(d\,s^{d-1}\) for dimension \(d=1,2,3,4\). Indeed the squared antisymmetric pairing of two unit spinors is s, and the coherent vectors use \(d-1\) symmetric copies. The sector distributions over d are
\[
 (1,2,3,4)/10,\quad(1,4,3,0)/8,\quad(1,0,0,0).
\]
The [finite entropy algebra](../row_26/AngularBalance.lean) uses the same weights. The comparison of directions requires sharing both outcomes. It does not assume that each side already knows the angle alone.

**Supply independently** a stationary spherical rim of areal radius \(r<L\), de Sitter horizon L, prompt reciprocal light paths between the indicated respondents and calibrated sender clocks in common units. Define \(q=\sqrt{1-r^2/L^2}\), \(k=r/(Lq)\). The physical central separation φ would give \(x=\sin^2(\phi/2)\). Test \(x=s\) directly or \(x=1-s\) with one bearing reversed. Reversing both leaves s unchanged. The [optical chord](../row_26/rim_resolution.md) has \(\cosh(\ell/L)=1+2k^2x\), so proper half round-trip time at the sending station is
\[
 \tau=q\ell=2Lq\, f_k(x),\qquad f_k(x)=\operatorname{asinh}(k\sqrt{x}).
\]
Keep every trial, including any calibrated zero-distance reply. A fixed offset and common positive clock gain are allowed. No synchronization between endpoints is used.

## 2b · A unique radius test

Take the symmetric and mixed conditional means above the alternating one, then their ratio. A single affine conversion of the mean time to the unresolved entropy response on **both** independent drives requires
\[
 \rho_*=\frac{\log2+3\log3/10}{(\log2)/2+3\log3/8}=1.348265183\ldots .
\]
This tests the whole response, as would be needed for a volume-corrected score. A separate varying volume term, or just one fixed-volume tangent, need not obey this test.

Subtract the two sector cumulative distributions from the alternating cumulative distribution. The results are
\[
 Q_S=s(1-s)(9+7s+4s^2)/10,\qquad Q_M=s(1-s)(7+3s)/8.
\]
Integration by parts gives gaps in units \(2Lq\) of \(\pm\int_0^1 Q_i f'_k(x)\,ds\), positive directly and negative after reversal. Thus ρ averages the strictly increasing \(Q_S/Q_M\) against \(Q_M f'_k(x)\). For larger k the ratio of new to old weights decreases strictly in x, since \(f'_k=k/(2\sqrt{x}\sqrt{1+k^2x})\). The covariance of an increasing and a decreasing function is negative by averaging the product of their differences on two independent draws. Hence ρ decreases strictly directly and increases strictly after reversal.

| Bearing | Small k limit | Horizon limit | Match |
|---|---:|---:|---|
| Direct | 544/435 | 6/5 | None |
| One reversed | 4/3 | 188/135 | \(1.22965082126<k<1.22965082128\) |

For the limits integrate \(Q_i\) against \(1/\sqrt{x}\) and \(1/x\) respectively. The endpoint zeros justify dominated convergence. The code brackets the crossing with 192-bit interval arithmetic by integrating powers against \(f_k\). The radius would be \(r/L=.775833325\). Even here the conversion would require **negative** gain, −5.311751 nats per unit \(f_k\). It reproduces the sector means only. With the offset fixed at \(d=1\), the conditional \(d=3\) score exceeds \(\log3\) by .00366046 nats.

**Aligned control.** Two aligned icosahedral panels give \(s=0,(1-1/\sqrt5)/2,(1+1/\sqrt5)/2,1\), with masses \((1,5,5,1)/12\) multiplied pointwise by \(d\,s^{d-1}\). The same cumulative ratio on the three open intervals is \(36/35,1.260652\ldots,8/5\). Both differences are positive throughout these intervals. The monotonicity argument therefore still holds. The direct small-k ratio is 1.236042 and the reversed one is 1.361795, already on opposite sides of the target and moving away. Inverting these frequencies to compute a uniform-roll average is a different operation from timing these same respondents.

## A held clock reading using only the blank

The blank weights on d are \((4,10,9,4)/27\). On continuous rolls, take mean readings \(T_1,T_2,T_3\) on successive thirds of **x**. The ordering in s first checks the orientation. Then
\[
 Y=(T_2-T_1)/(T_3-T_1)
\]
identifies k within this model. Indeed the adjacent gaps integrate \(f'_k\) against successive differences of the three conditional cumulative distributions. The ratio of those weights decreases from infinity through \((1-F_2)/F_2\) in the middle third to zero, where \(F_2\) is the middle conditional cumulative distribution. The same covariance argument makes Y strictly increasing. This calibration uses no entropy change.

* The sole candidate requires \(Y=.652181556\) against .626115823 for \(r/L=1/2\) in the same reversed convention. With error at most ε per mean, the residual \(T_2-(1-Y)T_1-YT_3\) has error at most \(2\epsilon\).
* On fresh trials with the same response, the two local positive drives of size \(1/6000\) must then shift the overall mean by −.000041440 and −.000065680 in units of the blank span \(T_3-T_1\). A drive at the opposite end leaves this marginal unchanged.

These shifts arise entirely from changing the probabilities of respondents. Every time conditional on x stays fixed. A positive result would still require an independent link between colour directions and physical bearings, clock and response calibration, and a test of changed geometry at fixed respondents. Nothing in the calculation establishes a varying physical area or propagation law.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.cap_delay` from the repository root.

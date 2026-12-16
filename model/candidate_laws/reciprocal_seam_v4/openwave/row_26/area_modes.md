# Can one area detector serve every pulse?

**At Inner, every single pulse in a four-dimensional family admits an area gain of 40. No common detector of the specified kind admits it.** Even with unlimited angular coverage the limiting gain is about 42.135 in the finite source quadrature. This is a test of an independently calibrated scale. It does not determine the scale or show that the detector measures area.

[Calculation](area_modes.py) · [Record](area_modes.json) · [Independent product check](test_area_modes.py) · [One pulse](deadline_floor.md) · [Independent gain test](shell_scale.md)

## 2a · The measured inputs

C and D use the [signed E,D paths](six_marks.md), 3,088 holders each. Taps 1542–1545 count two continuing writes per sweep. Use the supplied label \(s=1/8+n/960\). Take width 1/80 centred at \(1/2-1/32,1/2,1/2+1/32\), and 1/160 at the middle. Include real superpositions of their compact primitives, all prepared with the same hidden sign across directions. Each trial has one terminal setting. These are simulated v4 expectations with the specified preparation and phase controls.

For a vector of launch coefficients x, the empty rate c and agreement rates \(p_n\) on the unit-strength calibration give
\[
 x^T H x=1/c-1,\quad (M,E,P)=2N\sum_n(2p_n-1)(1,s_n,s_n^2)/c^2,\quad
 x^T W_r x=(2\pi/r)[E-\sqrt{1-r^2}(P+M/4)] .
\]
Recover each cross term by subtracting the two answers for a sum and a difference and dividing by four. H is the packet Gram matrix. It is real even as a complex inner product. The ordered blank comparison has imaginary part only at unit signed lag. The translated primitives are disjoint with a guard, and the two overlapping central ones are even about the same label. The tests check H against the lag record and hold out a superposition of all four launches.

W is the [enclosing scalar entropy forecast](sky_volume.md) in the six-mark quadrature. Transfer to the continuous field, common physical apertures and subtraction of all other terms need independent justification. In particular these numbers use the finite sign sum, without replacing it by a spline integral.

## 2b · A sharp joint test

Suppose Inner has **one fixed all-attempt reading** between 0 and 1, on one [collective launch](mark_limit.md). Its mean is proper area divided by the blank horizon area \(4\pi\), at matched proper volume. Thus its effect Z has blank mean \(p=r^2\). Allow independent ancillary controls. The preparation supplies all dependence on the drive, with no external launch label. This is a restrictive detector hypothesis. The question is whether the first-order balance \(\eta\,\delta A=-x^TW_rx\) could hold.

Choose H-orthonormal eigenmodes of W with eigenvalues \(\lambda_i\). Let \(D=1-\sum_j w_j^2>0\) for angular weights summing to one. On mode i the normalized one-occupied-pair vector \(U_i\) has coefficients \(\sqrt{w_j}\). The normalized two-occupied-pair vector \(V_i\) has coefficients \(\sqrt{2w_jw_k/D}\) on distinct pairs \(j<k\). Use real positive coefficients before the launch phase. The \(V_i\) are mutually orthogonal. Expand in drive t and average the common sign. The negative right slope is
\[
 \ell_i=p-\langle U_i|Z|U_i\rangle+\sqrt{2D}\,\Re\langle V_i|Z|0\rangle
       =\lambda_i/(4\pi\eta).
\]
The middle expression can be checked independently with the blank, \(U_i\), and the two coherent controls \((|0\rangle\pm V_i)/\sqrt2\), multiplying the difference of the last two means by \(\sqrt{D/2}\). These collective preparations require additional apparatus. They would predict the signed response before measuring it.

Since \(Z^2\le Z\), the squared norm available off the blank diagonal is at most \(p(1-p)\). Positivity on each \(U_i\) and orthogonality give
\[
 \boxed{\sum_i [\lambda_i/(4\pi\eta)-p]_+^2\le 2D p(1-p).}
\]
This also holds if the entropy ceiling requires at least the specified loss. For a nonnegative unbounded reading with finite blank variance, replace \(p(1-p)\) by that variance, provided the same expansion of its mean is justified.

**Sharpness for arbitrary effects.** Set \(v_i=[\ell_i-p]_+/\sqrt{2D}\). Use the rank-one effect \(|a\rangle\langle a|/p\) on the blank and doubles, \(a=p|0\rangle+\sum_i v_i V_i\). Its norm is at most one precisely by the bound. Add \([p-\ell_i]_+\) on each \(U_i\), zero elsewhere. All \(\ell_i\) here are positive. Mixed-mode doubles are orthogonal to every \(V_i\), so every real superposition has the required quadratic response. A different effect works for **each larger** η. This constructed detector encodes the target and has no claim to geometric calibration.

| Radius | η floor with a separate detector per real waveform | Common detector, infinitely many equal pairs | Common detector, two pairs |
|---|---:|---:|---:|
| 1/4 | 39.386 | 42.135 | 54.626 |
| 3/8 | 38.663 | 40.205 | 50.836 |
| 1/2 | 39.039 | 39.657 | 49.375 |

Each rim has its own test. At Inner and η=40, the left side is .133885 against at most .117188. Even lowering every eigenvalue by one and increasing p by .0001 leaves it above .130. This specifies required calibration accuracy, with all slope and quadrature errors included. No counting precision is assumed.

**A conditional strength check without fitting the pull.** If K equal pairs supplied exactly [one saturated shared bit each](guide_edge.md) on the unit horizon with no offset, \(4\pi\eta=K\ln 2\). Substituting \(D=1-1/K\) gives a minimum of 765 pairs at Inner for these ideal numbers. The capacity hypothesis would independently predict \(G=\pi/(K\ln 2)\) in the [shell comparison](shell_readout.md). Counting guide pairs establishes neither saturation nor their proper area. A many-trial nonlinear inference, separately changing apparatus or an area outside the assumed output range can evade the binary bound.

Replay from the repository root with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.area_modes`.

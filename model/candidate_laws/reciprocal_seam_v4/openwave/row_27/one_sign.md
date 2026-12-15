# One field sign reads the switch frequency at B

**P can predict a change in the BFA entropy term by counting positive readings on one port.** On the steady cosine preparations the exact conversion is
\[
  \Delta w_B=\Delta p/g,\qquad 400.30121538548<1/g<400.30121538549 .
\]
Here \(w_B\) is the [BF to AB switch probability](../row_26/price_noise.md) on separate unprobed-source copies. The coefficient follows from two interfering paths. No estimate of the GHI source, or of correlations between the two groups, enters.

[Calculation](one_sign.py) · [All paths and controls](test_one_sign.py) · [Electric calibration](joined_light.md) · [Joined release](../row_26/probe_paths.md)

## 2a · What P counts

Use those Level 202 registrations, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Prepare the [nine-holder source](../row_26/nested_screen.md) just before DG, retain HGIFBA, discard CDE unread and supply lowers at C and D. On the joined tree count two repeats of (CB,GI), (CD,BF), (DG,BA), GH with waits. Read nothing en route. Stop after mark 8. Use the same held-charge handoff, blank subtraction and fresh field clock as in [the port calibration](joined_light.md). P 1549354416 records whether port 0 on its first field write changes by **+4/9**. Count every trial in the denominator of p. This event is precisely I lower and H positive. With calibrated unit gain a per-trial error below 2/9 separates the three output levels.

The uniform BFA reference gives \(p=.09014184838607\) rounded. On the first cosine at \(+1/8\) versus \(-1/8\), the independent prediction is \(\Delta p=g(701/75264)=.00002326718\) rounded. Absolute frequency errors below .000011 per arm suffice to resolve this sign. These are required tolerances in a simulated follow-up with supplied preparation, stopping, clock alignment and readout.

## 1 · Why the other three colours cancel

Let \(a_j,t_j\) be the stay and transfer amplitudes after removing the incoming electric phase. For incoming and swapped fluxes \(E,E'\) in thirds, put \(h=(E^2-E'^2)/216=j/27,\ b=\pi/4,\ k=\sqrt{b^2+h^2}\). The registered turn gives
\[
 (a_j,t_j)=e^{i(h-b)}(\cos k-ih\sin k/k,\ ib\sin k/k).
\]
The initial fluxes are (−3,0,−1,−3,−1,−1,−1) on CB, CD, GI, DG, GH, BF, BA.

* I can receive a lower only on GI5. This forces the lower at D through DG3, a stay on GH4 and transfer on GI5. At CD2 it must have remained at D. The alternatives on CB1 are still orthogonal before the later CB turn. Summing over the other sites gives
\[
 p_I=|t_1a_{-1}t_{-1}|^2(|a_1|^2+|t_1a_{-2}|^2).
\]
  The positive sign is impossible through 4 and has this constant probability on 5 through 7.
* For both H and I lower at 8, the other lower must move on CD6, DG7 and GH8. DG now starts at +1 and finishes at +5. The shared probability factor is
\[
 K=|t_1a_{-1}t_{-1}t_{-2}t_{-3}t_{-1}|^2.
\]
  C must therefore be lower just after CB5. Either it stayed on CB1 and CB5 while B met F then A, or it moved to B, stayed there on BF2 and BA3 and came back. In the latter route CD2 also required a stay, and CB's incoming squared flux fell from 9 to 1 on marks 2 through 5. This gives a relative phase \(e^{8i/27}\). All remaining colour operations are shared isometries, including the initial GI turn. They cancel in the norm even for correlated inputs.

With \(X=S_{BF},Y=S_{BA},T_X=(1+iX)/(1+i)\), the two routes thus give
\[
 p=p_I-K\left\langle|A T_Y T_X+B I|^2\right\rangle,\qquad
 A=a_1^2,\quad B=e^{8i/27}t_1t_{-1}a_{-2}a_{-1}^2 .
\]
Here the square is the operator times its adjoint. Set \(z=A\bar B\), \(w_B=(1-\Re\langle YX\rangle)/2\) and \(s=\langle X+Y\rangle-\Im\langle YX\rangle\). Expanding \(T_YT_X\) gives, for **any six-colour preparation** on those slots,
\[
 p=c+d s+g w_B,\quad c=p_I-K(|A|^2+|B|^2),\quad
 d=-K\Re z,\quad g=-2K\Im z.
\]
The [interval check](test_one_sign.py) gives \(d\simeq-.00057049156,\ g\simeq+.00249811882\) and checks every permutation coefficient against an independent sum of paths.

## 2a · Calibration and its failure

Write F for the original nine-holder sweep. For every centred cosine \((F^k+F^{-k})/2\) minus its scalar mean, the three BFA pair means and imaginary cycle mean have zero slope. The [test](test_one_sign.py) takes exact traces for 42 orders on the determinant columns. This suffices since the cosines are polynomials in the self-adjoint first cosine on 42 dimensions, so degree 41 spans the powers. The identity term also pairs to zero with each swap and the imaginary cycle. Use only combinations preserving positivity. Hence \(s=2/3\) throughout the family from the uniform triple. The [entropy conversion](../row_26/matched_sources.md) gives
\[
 \Delta Z_B=k_B\Delta p/g,\qquad
 k_B=2\ln(32/5)/3\ \text{or}\ 3\ln(3)/10
\]
for the unresolved colour or [class](../row_26/class_screen.md) register respectively. The corresponding logical entropy has the opposite derivative at the uniform reference.

**Control.** A small first sine perturbation \((F-F^{-1})/(84i)\) is traceless and stationary. It leaves \(w_B\) unchanged but changes the swap sum and imaginary cycle by \(31/168\) and \(-11/192\) per unit, giving a false positive-sign frequency slope \(325d/1344\). Even holding all three pair means at zero is insufficient on arbitrary BFA inputs. An equal mixture of symmetric and alternating colours has \(w_B=0\). A three-cycle eigenvector with eigenvalue \(e^{2\pi i/3}\) has \(w_B=3/4\). Every swap takes it to the conjugate eigenspace, so all swap means vanish. Mix the former half and half with equal weights of the two conjugate cycles to get \(w_B=3/8\). The same p follows by mixing the former with just the positive-imaginary eigenvector in proportion \((3g/8)/(3g/4-d\sqrt3/2)\), giving \(w_B<.30\).

Outside the calibrated family, correct for \(d\Delta s\) before inversion. The entropy term also needs the pair and symmetry conditions of the chosen register. This port measures a source statistic. Its gain gives no independent physical area, volume, clock lapse or change in light propagation.

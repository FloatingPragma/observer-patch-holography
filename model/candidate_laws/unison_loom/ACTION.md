# One field action conditional on the recorded transfers

**1 · Repair, 2a · Field readings and 2b · Shared comparisons.** Unison Loom is a candidate. Choose a calibrated loss for carrying a hand round a face, a kinetic term for changing a link and a charge unit for a load transfer. Varying the same local action gives the link motion and the required change of electric balance. This constrains the field **given the recorded transfers**. It does not select the loads, detector noise or hand outcomes. The final OPH law remains open.

Receivers 0 and the last home can match both endpoint gain records, noisy loop traces and seam readings. The equations below predict the signal before detector error. The [tests](test_action.py) check the mathematics on an L1 chart and the logarithm domain on the [eight deliveries](manifest.json).

## Conventions and calibrations

Count active origin writes, with \(t=0\) denoting the opening of the first write. One dimensionless step \(h=1/3\) applies per write. Orient a seam \(s:i\to j\) from lower to higher home number. Write \(f_s^t\) for the **ordinary gain of \(i\)** at that contact. The charge relative to opening is
\[
 q_i^t=\ell_i^t-\ell_i^0,\qquad q^{t+1}-q^t=D f^t,
 \qquad D_{is}=+1,\quad D_{js}=-1 .
\]
The identity follows by adding the three local load changes. Compare the [sign-marked alternative](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/CONTINUITY.md) on Weave. These are load units. A neutral relative opening requires no inference about a stock's absolute electric charge.

Use \(G=S(U(3)\times U(2))\), \(X_p=iH_p\) in the [five-level code](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py), and \(\langle X,Z\rangle=-\operatorname{tr}(XZ)/5\). The link \(U_s\) maps columns from \(i\) to \(j\), and \(E_s\) is a Lie algebra reading in the frame at \(i\). The [first comparison](law.py) sets \(U_s^0=\exp(z_sX_p)\) with \(z_s=\sqrt{s_{\rm meter}}(\mathrm{lo}-\mathrm{hi})/2\) in the prescribed frames. Each independent imprecision has variance \(2/s_{\rm meter}\), so \(z_s\) is standard normal. Set \(E_s^0=0\). These are preparation choices. A frame change must transport the initial identification between homes as well as the pulse. Keeping a numerical identity link in every independently renamed frame would be inconsistent.

If a frame-independent scalar transfer makes an additive Lie algebra kick by itself, with no other directional input, covariance forces that kick into the centre. It must commute with both special-unitary blocks. Tracelessness leaves one line. Fix its normalization by the mean generator over all twelve labels,
\[
 Y=\frac1{12}\sum_p X_p=i\,\operatorname{diag}(1/3,1/3,1/3,-1/2,-1/2),\qquad
 \|Y\|^2=1/6 .
\]
The [port sums](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/ALGEBRA.md) give the identity. Each \(X_p\) has projection \(Y\) onto that line, including the three available pulse types. Put \(y(X)=\operatorname{Im}\operatorname{tr}_3 X=6\langle Y,X\rangle\). Hence \(y(Y)=1\). A single-seam source with no reservoir must add \(f_sY\) to account for the recorded gain in these units. Any other multiple fails on a nonzero transfer. Covariance alone leaves the scale free. The Hermitian generator \(-iY\) is the paper's hypercharge direction. The [declared electric charge](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L684) also has a weak component. No species assignment or coupling in SI units follows.

## Which round-trip comparison gives the potential?

For a face \(a\), compose transports in traversal order, using \(U_s^{-1}\) backwards. Call the return \(W_a\). Independent frame changes \(U_s\mapsto g_j U_s g_i^{-1}\) conjugate \(W_a\) at its base. The gauge paper's [three-number lemma and face energies](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L815) leave three positive invariant metric weights. An extra calibration selects equal trace weights in Loom.

Consider balanced probes \(\psi=(u,v)/\sqrt2\) with unit vectors in both blocks. Average isotropically in each block with vanishing cross moment. The twelve vectors \((e_i\pm e_j)/\sqrt2\) with \(i\) in the triplet and \(j\) in the doublet suffice. Their mean projector is \(\Sigma=\operatorname{diag}(I_3/6,I_2/4)\). The raw mean of half the squared discrepancy is
\[
 1-\operatorname{Re}\{\operatorname{tr}_3 W/6+\operatorname{tr}_2 W/4\}.
\]
Calibrate each level by its own root mean square amplitude. This fixes the positive block weights up to a common factor, since the calibrated second moment must be proportional to the identity. With unit mean squared amplitude per level,
\[
 L(W)=\frac1{10}\mathbb E\|\Sigma^{-1/2}(W-I)\psi\|^2
     =\frac1{10}\operatorname{tr}((W-I)^\dagger(W-I))
     =1-\operatorname{Re}\operatorname{tr}(W)/5 .
\]
The second equality uses \([W,\Sigma]=0\). The declared loop detector can compare the real traces of both blocks. A direct amplitude comparison needs a phase reference. Ordinary hand sign probabilities alone cannot distinguish \(W\) from \(e^{2\pi i/5}W\), which can change the loss. This ensemble explains the choice of loss and does not count as an additional archive measurement.

Take \(A_a=\deg(a)/6\) and \(V=\sum_a L(W_a)/A_a\). For small uniform curvature the integrated turn is \(A_a X\). A cost proportional to area at fixed \(X\) requires a weight proportional to \(1/A_a\) because \(L(e^{A_a X})=\frac12 A_a^2\|X\|^2+O(\|A_a X\|^4)\). The extension to large turns is a choice. For example, \(L+\lambda L^2\) with \(\lambda>0\) has the same quadratic part and different finite predictions. The [single-cell action theorem](../../../paper/screen_microphysics_and_observer_synchronization.tex#L1471) constrains a quadratic Abelian action on the internal thirty seams under locality and sixty turns. It does not fix this nonlinear action on the graph of homes.

Define \(B_s=\nabla_s V\) by \(U_s\mapsto U_s e^{\epsilon X}\). Cyclically move the differentiated factor inside the trace. For direction \(C_{sa}=\pm1\) of crossing and loop based at the low home \(i\), this gives
\[
 B_s=\sum_{a\ni s}\frac{C_{sa}}{A_a}\,\Pi_{\mathfrak g}(W_{a,i}).
\]
Here \(\Pi_{\mathfrak g}\) keeps the skew part of the block-diagonal matrix and removes its scalar trace part. Backward traversal gives the minus sign by differentiating the inverse. Reversing a face reverses both signs. The gradient transforms in the source frame and uses only the two incident rings.

## A local action

Introduce a comparison \(T_i^t\) between frames of home \(i\) at successive writes. This is an auxiliary variable for the variation. On an open interval choose frames so that \(T_i^t=I\), as in the [implementation](connection.py). Set
\[
 R_s^t=(T_j^t U_s^t)^{-1}U_s^{t+1}T_i^t,\qquad
 \beta(U)=\tfrac16\arg\det U_3,\qquad
 d\beta_U(UX)=\langle Y,X\rangle .
\]
The last equality follows from \(d\log\det U_3=\operatorname{tr}_3 X\). Hold observed \(f,q\) fixed. Choose the bi-invariant quadratic kinetic cost for a lifted increment, the opening potential and a linear source,
\[
 \mathcal S=\sum_t\left\{
 \sum_s\frac{\|\log R_s^t\|^2}{2h}-h V(U^t)
 +\sum_s f_s^t\beta(U_s^t)-\sum_i q_i^{t+1}\beta(T_i^t)
 \right\}.
\]
Use smooth local branches with \(\log R\in\mathfrak g\). Branch changes of \(\beta\) add multiples of \(2\pi/6\), constants in the variation at fixed transfers. The kinetic branch matters separately below. No globally single-valued real action on arbitrary windings is assumed.

Under independent frame changes \(g_i^t\), transform the spatial links at time \(t\) and \(T_i^t\mapsto g_i^{t+1}T_i^t(g_i^t)^{-1}\). Then \(R_s^t\) is conjugated at \((i,t)\). With \(\theta_i^t=\beta(g_i^t)\) the source change on compatible lifts is
\[
 \sum_t\{-\theta^t\cdot Df^t-(\theta^{t+1}-\theta^t)\cdot q^{t+1}\}.
\]
It telescopes to \(\theta^0\cdot q^0-\theta^{\rm end}\cdot q^{\rm end}\) by continuity. Conversely, arbitrary infinitesimal phases at interior writes test each interior continuity equation. This extends the [Abelian pairing calculation](../../../Lean/Geometry/PortChargeMinimalCoupling.lean#L470) to these determinant phases. The charge at the **end** of the same write belongs in the temporal term.

Choose \(T=I\) for evaluating the variations and put \(E^{t+1}=h^{-1}\log R^t\). The kinetic differential is \(\langle E^{t+1},R^{-1}\delta R\rangle\). Differentiating the exponential averages conjugates of the log variation, and the logarithm commutes with all those conjugating exponentials. Vary \(U_s^t\) at an interior time by \(U_s^t X\). Its incident kinetic terms give \(\langle E_s^t-E_s^{t+1},X\rangle\). The other terms give \(\langle f_s^tY-hB_s^t,X\rangle\). Stationarity yields
\[
 E_s^{t+1}=E_s^t+f_s^tY-h B_s^t,\qquad
 U_s^{t+1}=U_s^t\exp(hE_s^{t+1}).
\]
The opening uses the given incoming momentum \(E^0=0\). Equivalently a free initial endpoint in the variation gives zero incoming momentum, then the preparation selects the initial link. With prescribed inputs these assignments are unique. The [gauge paper](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L865) drifts before kicking. Without forcing the two orders are conjugate by the drift. A comparison with data must retain the specified order of source and detector.

Vary \(T_i^t\) at the identity by \(\xi_i\). Then \(R^{-1}\delta R=\xi_i-\operatorname{Ad}_{(U_s^{t+1})^{-1}}\xi_j\). The temporal equation is precisely
\[
 \mathcal G_i(U^{t+1},E^{t+1})=q_i^{t+1}Y,\qquad
 \mathcal G_i(U,E)=\sum_{s^- = i}E_s-\sum_{s^+=i}U_sE_sU_s^{-1}.
\]
There is an independent proof valid for **all** angles. Gauge invariance of \(V\) implies \(\mathcal G(U,B)=0\) by varying a single frame. Centrality gives \(\mathcal G(U,fY)=(Df)Y\). The drift leaves the updated momentum and its transported value unchanged. The step therefore preserves \(\mathcal G-qY\), initially zero. Applying \(y\) cancels transports and internal seams, so every regional boundary sum changes by the region's load gain. The [balance reader](balance.py) tests this component. Noncentral components cannot in general be summed over a region without parallel transport.

### When is the logarithm legitimate?

If every eigenvalue of \(-ihE'\) lies strictly between \(-\pi\) and \(\pi\), the principal logarithm recovers \(hE'\). Beyond that, the principal branch can discard a winding and even lose tracelessness. A smooth local lift around the specified \(hE'\) still works whenever the exponential differential is invertible. In a diagonal basis it multiplies each off-diagonal entry, up to phase, by \(\sin(d/2)/(d/2)\) for eigenangle difference \(d\). Only nonzero multiples of \(2\pi\) within a block are singular. No link-only inference can select arbitrary missing windings.

Even at a singular increment, a finite lifted path admits a local variational description. For the kinetic term alone subdivide the comparison from \(T_j U^t\) to \(U^{t+1} T_i\) into \(m\) links of step \(h/m\) using auxiliary intermediate group elements. Choose \(m\) so all lifted subincrements are small. Use the same sum of kinetic costs and vary the intermediate points. With no source or potential there, the incoming and outgoing momenta must coincide by the same differential. Multiplying the \(m\) increments gives exactly \(\exp(hE')\), and the endpoint variations are unchanged. This introduces no extra observer writes. It proves stationarity near a chosen lift, without asserting uniqueness from the two endpoints.

**Numerical domain.** On all eight receipt pairs we replayed 180,720 seam increments from the first contrasts and the load tuples. Both [the implementation](connection.py) and [the independent decoder](reader.py) gave a largest absolute eigenangle of about 0.802 radians, below \(\pi\). This checks the calculated lifts in floating point. It is neither a direct measurement of five eigenangles nor a rigorous error bound on the exact trajectories. The two replays agreed to within \(5\times10^{-12}\) per link matrix entry through the first 24 writes in this check. Their final entries at write 165 of L2-6093 differed by as much as 1.77. The [forecast cap](PLAN.md) matters even when no branch cut is approached.

## Work and stability

Use summed inner products over seams and \(K=\|E\|^2/2\). If the transfer is applied first, the kinetic increment at fixed link is exactly
\[
 K(E+fY)-K(E)=\sum_s f_s\,y(E_s)/6+\sum_s f_s^2/12 .
\]
This is the convention of the source work in the balance reader. It measures a change in the chosen energy. No material energy account paying for it has been inferred.

For the **whole** step put \(H_* = K+V-\frac h2\langle E,B\rangle\), and use primes for the updated readings. Direct expansion of \(K'-K=\langle (E'+E)/2,fY-hB\rangle\) gives
\[
 H_*'-H_*=\langle (E'+E)/2,fY\rangle+\mathcal R,\qquad
 \mathcal R=V'-V-\tfrac h2\langle E',B+B'\rangle .
\]
These two work conventions differ by a kick cross term. The remainder is the trapezoidal error for integrating the derivative of \(V(U\exp(\tau E'))\). Differentiating the loop products three times, each derivative costs at most a factor \(\|E_s'\|_{\rm op}\) and each undifferentiated factor is unitary. The normalized trace is bounded by operator norm. Thus
\[
 |\mathcal R|\le\frac{h^3}{12}\sum_a\frac1{A_a}
 \left(\sum_{s\in a}\|E_s'\|_{\rm op}\right)^3 .
\]
Also \(\|\Pi_{\mathfrak g}(W)\|^2\le\|W-I\|_F^2/5=2L(W)\). Two faces meet each seam and \(\deg(a)/A_a=6\), so squaring the gradient gives \(\|B\|^2\le24 V\). Consequently
\[
 |H_*-(K+V)|\le \sqrt3\,h(K+V).
\]
This controls the sign of \(H_*\) at \(h=1/3\). Neither estimate implies exact nonlinear conservation or a uniform bound over arbitrarily many forced writes.

For weak links \(U_s=\exp(\epsilon\alpha_s)\), small momenta and no transfers, the linear gradient is \(C A^{-1} C^T\alpha\) independently on each of the twelve orthonormal components. The quadratic model has \(\mathcal R=0\). With consistent face orientations the [area bound](../../../Lean/Screen/AreaWeightedFaceStep.lean#L210) gives \(C^T C\le9 A\). Thus the linear \(H_*\) is bounded below by \((1-3h/2)(K+V)\), positive on nonzero momentum or curl for \(0<h<2/3\). This is the [screen step](../../../paper/screen_microphysics_and_observer_synchronization.tex#L670) with kick first. The actual first contrast has order-one width. The weak, source-free approximation, canonical quantum commutators, quiet preparation and continuum calibration require separate evidence on this law.

## Checks

~~~sh
python -m pytest -q -s model/candidate_laws/unison_loom/test_action.py
~~~

The checks compare all five calibrated levels, scalar normalization, independent face products and directional derivatives, stationarity under variations of both kinds of link, independent frame changes, Gauss balance, nonlinear work and the full linearized span. Controls include a common fifth-root phase, reversed source sign, omitted temporal source and the raw balanced-probe average. The last test prints the numerical domain check.

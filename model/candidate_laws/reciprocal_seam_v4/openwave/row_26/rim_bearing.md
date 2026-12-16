# Four comparisons locate an exterior pulse in the supplied sky chart

**Four survey settings recover a bearing and a ratio of distances even with unknown common gain.** A nearer source inside the rim can give the same probabilities everywhere on it. One comparison off that rim distinguishes the two placements. This tests the [two-source overlap](pair_rim.md) without giving the decoder the bearing, distance or source strength.

[Recorded probabilities](rim_bearing.json) · [Calculation](rim_bearing.py) · [Tests](test_rim_bearing.py)

## 2a · What is recorded

Use the [signed E,D paths](mark_limit.md) with width 1/80, \(N=960\), m=.5 and \(s_i=1/8+i/N\). Each path counts two continuing writes per sweep. At each setting X the controller draws a uniform direction ν and uses the nearest stop to \(m-\nu\cdot(X-X_i)\) for source i. Two independent path pairs use that same stop and share a hidden sign. For product Z of their tap answers, report yes with probability \((1+s_i Z)/2\). Keep every trial. From the yes frequency p and the single-pair blank probability c read
\[
 U_i(X)=4N^2(2p-1)/c^2.
\]
The [sign identity](signed_marks.py) and full bins give \(U_i=E_i/|X-X_i|\), where \(E_i=(\pi/N)\sum s_j h_j^2\). Indeed a bin has probability \(1/(2N|X-X_i|)\). The saved probabilities are simulated expectations. The delay controller uses a supplied Euclidean chart. It knows both placements. The decoder receives the settings and rates only.

Put A at zero. Use a radius \(R=1/32\), take A once at that radius and B at the four \(Rn_j\) with \(n_j=(\pm1,\pm1,\pm1)/\sqrt3\) of positive sign product. Keep the orientation of B fixed on copies. No external alignment of the unknown source axis is needed. The survey directions \(n_j\) are distinct from the tap draws ν.

## Inversion and held comparisons

Set \(z_j=U_B(Rn_j)^{-2}\). For \(X_B=d\,e\) and common positive amplitude G including detector gain,
\[
 z_j=a-v\cdot n_j,\qquad
 a=(d^2+R^2)/G^2=\overline z,\qquad
 v=2Rd\,e/G^2=-3\overline{zn}.
\]
The last two equalities use the zero mean and second moment \(I/3\) of the four directions. With \(k=|v|/a\) and the exterior choice \(d>R\),
\[
 e=v/|v|,\qquad d/R=(1+\sqrt{1-k^2})/k,\qquad
 G=\sqrt{(d^2+R^2)/a}.
\]
The first two results survive multiplying every B contrast by one positive constant. Three sites alone can leave two exterior centres related by reflection in their plane. Four noncoplanar sites remove this ambiguity.

Settings 5–8 are the opposite directions. Setting 9 is \(2R(1,0,0)\). All five probabilities are predicted from the first four by the same distance rule. On the calibrated trials \(G=E_B\), and \(E_A=R U_A\). The inferred unit vector is \((2,-3,6)/7\). The overlap and its gradient with respect to the position of A are \(C=E_A E_B/d\) and \(Ce/d\).

| Recovered d | B translation in sweeps | C | Predicted ninth yes | Interior control |
|---|---:|---:|---:|---:|
| 1/16 | 0 | 3052.427 | .5000191331 | .5000119233 |
| 1/8 | 0 | 1526.213 | .5000116440 | .5000058836 |
| 1/8 | 6 | 1545.291 | .5000117896 | .5000059572 |

Doubling the distance quarters the gradient. Delaying the launch six sweeps multiplies it by 81/80. Reversing B reverses the inferred vector. Hiding a uniform choice of no rotation or a half turn about one of the three coordinate axes leaves all four probabilities equal. A common orientation on copies matters.

## Which side of the rim?

Replace d by \(R^2/d\) on the same bearing and retain the signal with probability \(R/d\), otherwise reporting a fair bit. Every rim distance shrinks by exactly \(R/d\). **Even infinitely many directions at R would agree.** This control preserves c. For shift l the maximum signal-bin displacement from m is bounded by \((13.5+l)/N\). Even the nearest point on the whole rim to the image source clears this, since \(R-R^2/d\) is 1/64 at the shorter distance (l=0) and 3/128 at the longer one (l=0,6). Setting 9 also clears the pulse. All delays fit within the 770-sweep menu.

At setting 9 the exact discriminator is
\[
 H=z_9+2v_x-5a/2=3(R^2-d^2)/(2G^2).
\]
Thus the sign selects the branch even without knowing G. The smallest gap between the two ninth rates is greater than \(5.76\,10^{-6}\).

At absolute rate error \(\epsilon=10^{-8}\) per setting, let
\(\delta=(1-2\epsilon/\min_j(2p_j-1))^{-2}-1\) on the settings in use. Each z changes by at most \(\delta z\), so changes of a and v are bounded by \(\delta a,3\delta a\). The error in H is at most \(\delta(z_9+8.5a)<.042a\) against \(|H|>.89a\). Using only the first four, the angular error is at most \(\arcsin(3\delta/k)<.79^\circ\), and k lies between \((k-3\delta)/(1+\delta)\) and \((k+3\delta)/(1-\delta)\). The [record](rim_bearing.json) gives the corresponding exterior ranges. These are sufficient tolerances about the simulated rates with fixed settings and common calibration. No achieved counting precision is assumed.

**2b · Scope.** The extra setting tests the supplied spatial rule and placement. Changes of gain by direction, delay drift or a different timing rule need separate checks. The absolute gradient requires calibrated amplitudes. No receiver has measured an independent light bearing, geodesic distance or acceleration from these comparisons.

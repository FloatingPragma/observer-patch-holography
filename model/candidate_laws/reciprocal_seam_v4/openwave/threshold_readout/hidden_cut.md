# One more number from the same flux records removes an apparent resonance

**There is a frequency at which a nonzero drive gives zero linear response in all eight mean fluxes. The mean square on just one of those links still responds.** The eight-variable field equation has a pole there. The pole survives changing gains, delays or the basis of the eight channels. Keeping the additional local reading removes it on both stationary preparations.

[Terminal records](hidden_cut.json) · [Calculation](hidden_cut.py) · [Checks](test_hidden_cut.py) · [Source oscillator action](staggered_action.md) · [Charge-sector control](sector_clock.md)

Use the [held nine](../row_15/nine_meter.md) and the compensating tenth on holders 1557806147 through 1557806862. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies contacts and order. These are simulated follow-ups. Keep all fields and waits, zero exterior, parked faces and exchange 8 held. Use the lowest stationary duration line of N or P. The first nine carry zero or +1 e. Each sweep takes four continuing records including waits.

## A check on stopped copies

At the [eight appointments](reciprocal_clock.md) the neighbours can apply a small phase proportional to flux in thirds. They measure that flux on fresh copies. They can square each individual reading before averaging. On N the additional question uses 1557804864 and 1557804352. On P it uses 1557806464 and 1557806848. No new terminal apparatus is needed.

| Launch | Drive angle per sweep | Smallest absolute internal transition | Largest absolute mean slope | Predicted square slope | Observed square slope |
|---|---:|---:|---:|---:|---:|
| N | .003419326057 | .007262915 | <.000002 | 7.014868 | 7.014868 |
| P | .001955777724 | .002094689 | <.000002 | .247183 | .247184 |

The angles and additional cuts were selected by inspecting the source calculation. Choose the complex unit drive d from the eight means alone, taking the eigenvector of least absolute response and rotating the first component of magnitude above .6 to positive real. Use the unrounded vector for replay. In sweep n apply $\exp(i\epsilon F_j\,\mathrm{Re}(e^{in\omega}d_j))$ at each appointment. Take both signs of $\epsilon=10^{-6}$. Read the eight fluxes and the extra square at their appointments in sweep 4, counting from zero. Divide each difference by $2\epsilon$. The square is held out of the drive calculation. There is no square pulse.

**Starting condition.** The prediction concerns a sustained harmonic response. A lossless guide also remembers the turn-on. Supply the first-order oscillating preparation below to remove that transient. Starting on the unmodified line instead gives maximum mean slopes above .81 on N and .30 on P. The finite stops test the harmonic solution on this controlled input. They do not independently resolve a period thousands of counts long.

The terminal means are saved in trillionths. Absolute error $10^{-9}$ per mean including preparation and detector errors adds .001 to a slope. For the ideal input the central difference error is below .00007. Indeed subtract a scalar from each pulse generator to bound its norm by 4.5. The sum of driven norms through the stop is at most $5\sqrt8\,4.5<64$. The initial tangent norm is below 20. For the unnormalized input, the product rule bounds the third derivative of an output of norm ≤36 by $2\cdot36\cdot168^3$ on this interval, using $168=2(64+20)$ for both sides of the expectation. Normalizing adds at most $36\cdot168\cdot20^2\epsilon^2$ to the slope error.

## Response from the registered turns

Use the [staggered clock](staggered_action.md) with whole sweeps as frequency unit. Fold the appointments into slots (3,2,1,0,3,2,1,2) within each sweep. Changing a port origin by a full sweep rephases it. Write $V$ for the sweep divided by the launch multiplier, $x$ for its normalized stationary line, and $B_j$ for the measured observable pulled back to the sweep boundary through the preceding turns. Put $b_j=(B_j-\langle B_j\rangle)x$ in the columns of b. Include the square as a ninth observable. For a square matrix response its conjugate source is a *formal* infinitesimal phase proportional to that square. The experiment uses only the first eight columns.

A real phase vector J changes the first-order amplitude by $\xi_{n+1}=V(\xi_n+i b J_n)$. Discard the common scalar phase. In sweep n, observable i also sees the earlier pulses of that sweep, giving the direct term $P_{ij}=-2\,\mathrm{Im}(b_i^\dagger b_j)$ if j precedes i and zero otherwise. Simultaneous questions commute. The solution at a real drive angle is

$$
 X_\pm=i(e^{\pm i\omega}I-V)^{-1}V b,\qquad
 M=b^\dagger X_++\overline{b^\dagger X_-}+P .
$$

Append zero to d. Prepare the normalized $x+\epsilon\xi_0$, where $\xi_0=(X_+d+X_-\bar d)/2$ is projected off x to remove numerical leakage. The predicted slope vector is $\mathrm{Re}(e^{in\omega}Md)$. This computes the harmonic solution directly before any elimination of the observed fields. M is Hermitian. For a relative angle θ, $i/(e^{i(\omega+\theta)}-1)$ has imaginary part −1/2. The skew part left by the two frequencies is cancelled exactly by P.

## Which degree of freedom carries the pole?

Call the upper eight by eight block A. Neither tested band contains a propagation pole. The [calculated transition spectrum](sector_clock.md#which-lines-enter) bounds the distance to every multiplier from the two centre frequencies by more than .000138 in chord units, including the launch. On the two sides of each centre at ±.000001 radians, the number of negative eigenvalues of A is 0 then 1 on N and 2 then 3 on P. The smallest absolute endpoint eigenvalue exceeds .000005. Hence A loses rank inside each band. This rank loss is invariant under arbitrary nonsingular input and output changes at that frequency.

The **full M stays invertible** throughout each band. Let $r=10^{-6}$, let l be the centre chord clearance, and use the centre matrices to form

$$
 T=\sum_{Y=X_+,\overline{X_-}}\|Y M^{-1}\|_F\,\|Y\|_F .
$$

The resolvent identity gives $\|M^{-1}\delta M\|_2\le rT/(1-r/l)$. To see this, factor each difference of resolvents as the scalar frequency displacement times the centre and shifted resolvents. The shifted right factor applied to Vb costs at most $\|Y\|_F/(1-r/l)$. The left factor has norm at most $\|YM^{-1}\|_F$ by Hermiticity of the inverse and unitarity of V, which makes the resolvent normal. The bound is below .81 even increasing T by 1%. These are numerical source checks assuming the registered matrices and spectral clearance, not certified measurements of the entire spectrum. Endpoint operator errors below .000005 preserve the signs. The receipt stores endpoint eigenvalues and minimum full singular values in ten-millionths and T in hundreds.

Thus precisely one drive direction is lost at a singular frequency, and its square response cannot vanish. In the harmonic quadratic equation write $K=M^{-1}$ and s for the square. Eliminating s gives

$$
 A^{-1}=K_{FF}-K_{Fs}K_{ss}^{-1}K_{sF},\qquad
 K_{ss}=\det A/\det M .
$$

The zero of the scalar $K_{ss}$ gives a pole of the induced interaction. K itself stays finite. This is a frequency-domain reduction of the linear action on the stated launch. It establishes no local nonlinear action for a free vacuum.

**Implication for OW-23.** The signal is an actual change in the effective relation among the eight means. It depends on which moments the observers keep. Both scales lie below the first internal lines. The [independent charged transfer settings](sector_clock.md) can move the first transfer line while leaving every quantity here fixed, since all nine questions preserve the held end charge. This mechanism supplies no onset from a lightest charged excitation and no universal spatial running law.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.hidden_cut"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_hidden_cut"
~~~

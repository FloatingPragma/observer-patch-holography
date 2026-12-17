# A fresh central reference for the ruler

**What changed.** Give the observer two independent admitted scores, one at its chosen setting and one at the centre of that survey. Use their difference for the geometry only. This removes the [finite mismatch](FINITE.md) at the common origin, including the tilt dependence of the old reference value. Keep the original H entropy and two-bank action unchanged. This is an alternative calibration tested after the failure. All counts are simulated follow-ups under the [same registration](README.md#2a--who-compares-what).

[Plan](PLAN.md) · [Count generator](centred.py) · [Receipt](centred.json) · [Tests](test_centred.py) · [Geometry and independent checks](../centred/README.md) · [Lean implication](Agreement.lean)

## 2a · An observer comparison that distinguishes the two references

Take the sharp polarization $u=(3/5,4/5,0)$ and common gain $d=7/128$ before activation. For each sign of $\epsilon=1/36$ write $E=\pm\epsilon d^2$. Let $b$ be the signed, gain-normalized polarization after the [filter](../matter/EQUAL.md). The original controller compares a score at $y$ to one drawn from the equilibrium pilot mixture. The original activation probability conditional on admission is
$$
 p(y)=\tfrac12+E q(y),\qquad
 q(y)=(|b|^2/6-(b\cdot y)^2)/28 .
$$
For the **ruler** alone, draw the second score from a fresh report admitted at $0$. Each arm has success probability $7/32$. Retry each on its own, keeping both failure totals. The same switch is affine in the difference of the two scores. Its probability becomes
$$
 p_c(y)=\tfrac12+p(y)-p(0)=\tfrac12-E(b\cdot y)^2/28.
$$
This is an ordinary decision on two independently drawn scores. One never subtracts comparable probabilities in the controller. A common hidden activation pilot on both sides or centring the entropy receiver as well would change the experiment. A central reference costs a second admission for every label used by the geometry apparatus. Masking by the [two clock marks](PROOF.md) and the confirmation rule are unchanged.

Let $\beta$ be the reference tick rate, $z=\sqrt2\beta$ and $s=\sqrt{1-|y|^2}$. The measured opening is
$$
 Q_E(y)=\tfrac12-\frac{z s\, t}{1+4t^2},\qquad t=E(b\cdot y)^2/28.
$$
At $0$ it is fair at every drive. This is directly distinguishable from the old gate. The blinded control draws each activation pilot independently of its admission signs. It preserves each admission rate and erases the angular contrast.

### From finite counts to a normal and a held direction

Read $Q$ either from a nonblank angular answer or from $2\nu^2/s^2$ on an independent clock bank with tick rate $\nu$. Given $w=(Q_- - Q_+)/(2zs)$ the exact small-branch inverse is
$$
 (b\cdot y)^2=\frac{28}{\epsilon d^2}
              \frac{2w}{1+\sqrt{1-16w^2}} .
$$
The branch is fixed by $|t|<.001$ on this panel. Sum the three squared projections at $y=.8e_i$ and divide by $.64$ to get $|b|^2$. Fit the symmetric form with the fixed [ten-normal inverse](../panel.py). Predict its contraction on the eleventh normal and independently on the tangent lift of $y=(7,7,-7)/16$ in that cut. For $n=(\gamma,w_n)$ the lift is $(w_n\cdot y,y+w_n(w_n\cdot y)/(1+\gamma))$. This predicts an off-axis response using just the ten prior normal readings. No component of $u$ enters that inverse.

| Normalized quantity | Forecast from ten angular surveys | Held angular measurement | Held clock measurement |
|---|---:|---:|---:|
| Normal | $1.37018\pm.09363$ | $1.37210\pm.02312$ | $1.37080\pm.07706$ |
| Oblique tangent | $.37476\pm.11904$ | $.37492\pm.00454$ | $.37601\pm.01390$ |
| Blind normal | $0$ | $.00067\pm.02312$ | $-.00245\pm.07706$ |

The old [source](../matter/EQUAL.md) and [entropy ticket](../matter/MASK.md) independently give $1.37244\pm.00389$ and $1.37169\pm.04057$. The prepared sharp predictions are $(41/35)^2$ and $(49/80)^2$. The clock-only ten-survey prediction for the oblique reading is $.37021\pm.39677$ and cannot exclude zero. The intervals follow [the sampling calculation](MEASUREMENTS.md) through monotone inversions conditional on the realized $\beta$. The same value is used in generation and recovery. Its uncertainty relative to the limiting geometric calibration is separate. The small nonlinear mismatch of the old rule was well below this counting precision. The exact distinction rests on the construction, with a separately resolvable change at the centre.

## 2b · An exact local implication

Take the stated [round statistical chart](../../sky/METRIC.md) and let $\gamma$ be its unit metric. For the mark ruler use $2Q_E\gamma$. Including all position information in the blank rate adds $2\,dQ_E\otimes dQ_E/[Q_E(1-Q_E)]$. At the common pole $O$,
$$
 Q_E=\tfrac12,\quad dQ_E=0,\quad
 \nabla^2Q_E=-zE\,bb^\top/14 .
$$
This follows by differentiating the observed switch. Its nonlinear denominator first contributes at degree six in position. The rank-one Hessian kills the extra sectional curvature term in [the full statistical ruler](FINITE.md). In either geometry the half scalar curvature excess on the cut is exactly $-2\Delta Q_E=zE|b|^2/7$ at $O$. No drive expansion has been used.

Assume the programmes represent matched unit normals at one event with the stated frame identifications and zero extrinsic correction. The Gauss identity gives the same number for $a^2(G+\Lambda g)(n,n)$ with $\Lambda=3/a^2$. On the separate action journal the signed change per accepted offer is $2k E|b|^2/168$. With the [same duration and area calibration](../SCREEN.md#the-remaining-physical-comparison) this gives $8\pi G_N a^2 T(n,n)=(32/\pi)E|b|^2/168$. The limiting reference rate makes $z=4/(3\pi)$, so these are equal. At finite calibration the geometric side acquires the measured multiplicative error $\beta/\beta_{\rm ideal}$.

[Agreement.relative](Agreement.lean) applies the OPH [window proof](../../scopes/Window.lean) to the ten equations. Its inputs explicitly include clock conversion, source, Hessian trace and Gauss. This is a tensor equality at the shared event. For a sharp polarization a [common smooth representative](../centred/README.md) realizes the cuts and gives exactly the required tensor. Symmetry, rank one and the common $p=(1,u)$ matter here. The full Fisher conclusion at finite drive need not hold for arbitrary mixtures.

Equivalently, in [the paired small-ball comparison](../matter/BALANCE.md) use the unmodified entropy ticket. Its entropy half-difference divided by $R^4\cos r$ is $2E|b|^2/(315\pi)$ bits in the paired normalization before removing the gain. The fixed-volume area coefficient is $-zE|b|^2/210$ by the small-ball identity. They cancel exactly in the limit of shrinking balls at fixed nonzero drive. The binary entropy is even between the two drives. This result does not require stationarity of that separate binary term about each drive. At first order on finite balls the new length response differs from the old one by $-z|b|^2s/168$ per unit $E$. Since $(\Delta+3)s=0$, the fixed-volume response is unchanged.

### Scope and a failing continuation

[Two tilted readings](OVERLAP.md) exclude a regional extension by merely retuning complementary apertures with the same nodal response and source. For the actual conformal mark geometry a common local multiplier of the source excess fails as well.

No arbitrary new conversion between source and geometry was fit. There are still substantive choices. The clock reference, confirmation and ruler are selected operations. The source is the **uncentred** H action. Counting only changes of the new relative score as the full source would give zero at the pole. A duration per consumed offer, treatment of the auxiliary controller, a common physical event and the identification of proper volumes and free clocks remain hypotheses.

The stationary light-cone shortcut fails here too. With $\rho=|y|$, at the unit-gain rest setting use the [static assignment](../radar/CONE.md) $N^2=2s^2 Q$, $A=2\rho^2Q$. At the pole $Q=1/2$ on both signs. Hence $\partial_E\overline{(N^2+A)}/(2\rho^2)=-z s/84<0$, because the three-axis mean of $(u\cdot y)^2$ is $\rho^2/3$. The required tip value in this convention is positive. Spatial cuts through $O$ and successive receptions on an outgoing light cone ask different questions. Inferring those receptions by holding the spatial readings fixed in time is excluded. Compare instead the [two-launch curvature observable](../radar/COMMUTATOR.md).

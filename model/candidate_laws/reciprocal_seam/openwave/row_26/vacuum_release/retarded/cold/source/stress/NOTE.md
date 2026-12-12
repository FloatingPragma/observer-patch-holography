# Which source does the local clock weigh?

**The owners can change the measured exposure energy by 0.68676465 while keeping every sharp charge and stock frequency fixed.** On this comparison the entire change is the signed work that predicts the [magnetic shell](../NOTE.md). A charge measurement at two later exposures recovers it independently. Two controls show why a general change of the clock rate weighs more than this signal.

[Plan](DESIGN.md) · [Counts and contrasts](readings.json) · [Simulation](charge.py) · [Independent checks](test_charge_spectrum.py) · [Finite algebra in Lean](Balance.lean)

## A stationary transfer with identical addresses

Use the [isolated 90-word component](../../../clock_pair/shield/band/NOTE.md), uniform in colour within each of the three sectors $ac,ad,bd$. Use the weak limit with one free field comparison between successive small exposures. All 37 incident contacts enter the measured hand. The prepared openings, phases and choice of accumulated exposure as clock coordinate are supplied. These are simulated probabilities in the projected limit. No finite waiting-time estimate is assumed.

The four central owners distinguish the three sectors by the locations of the two lowers. In the source frame the component of electric dipole along the active bonds, in thirds times face pitches and multiplied by $\sqrt3/4$, gives $Z=\operatorname{diag}(1,0,-1)$. The two active contacts are 01 and 23. With blank visibility $F$, the generator on this subspace is

$$
 H=16I+Z^2+A,\qquad
 A=-\frac F2\begin{pmatrix}0&1&0\\1&0&1\\0&1&0\end{pmatrix},\qquad
 D=\langle A\rangle .
$$

Let $s=\sqrt{1+2F^2}$, $a=(s+1)/2$, $b=(s-1)/2$. In increasing energy order the gaps are $a,b$. The probabilities $p=\langle Z^2\rangle$ of an outer sector are $b/s,1,a/s$, while $D$ takes values $-2ab/s,0,2ab/s$. These follow by separating the antisymmetric outer combination from the other two modes.

After inspecting the controls below, compare the highest mode against a mixture of the lowest with probability **$b/a=0.25561027$** and the middle otherwise. Withhold the mixture label. This weight is also obtained by matching the probability of the central sector alone. Both preparations have sector probabilities $(0.398213,0.203575,0.398213)$. The conditional colour vectors agree, so the entire blocks within each sector agree. Every observable preserving sectors has identical expectation, including its first variation if the same conditional preparation and support are used. Coherent transfers between sectors remain visible.

Exactly $\Delta p=0$ and $\Delta W=\Delta D=2b=s-1$. Each active contact gives $b$ of the increase. In units of the [pooled survey](../../dual/NOTE.md) per unit weak drive rate, the leading prediction is **0.002756273**. The earlier finite coefficients give 0.002757764 and 0.002757761 at 334 and 392. Neither the mixture weight nor the energy conversion uses those coefficients.

## Recover the signed term with a charge detector

1. Start in sector $ad$ with uniform colours. Its outer probability at exposure $t$ is $2F^2\sin^2(st/2)/s^2$. The ratio at 2 and 1 fixes $s$ since $1<s<\sqrt3$. The unit diagonal offset gives $a,b$.
2. On each stationary preparation imprint $e^{i\theta Z}$ at opening. At exposure $t$ record only the charge address. On fresh copies form $r(\theta,t)$, half the mean $Z$ at $+\theta$ minus the mean at $-\theta$. Only harmonics one and two occur. Thus the derivative at zero is $R(t)=(1-\sqrt2)r(\pi/2,t)+2r(\pi/4,t)$.
3. For populations $p_j$ in levels $E_j$, expanding the commutator gives
$$
 R(t)=2\sum_{jk}p_j|Z_{jk}|^2\sin[(E_k-E_j)t].
$$
Only opposite reflection parities connect. Solve for the two sine coefficients at exposures 1 and 2 and withhold 3. The determinant is $2\sin a\sin b(\cos b-\cos a)>0$. The first frequency moment is $R'(0)=\langle[Z,[H,Z]]\rangle=-D$.

The three recovered signed works are $-0.546957,0,+0.546957$. The held derivatives are $-0.316013,1.681683,-1.365670$, agreeing with the forecast within $10^{-11}$ on simulated means. A derivative can exceed the range of a single charge reading. For fixed calibrated gaps and sine matrix $M$, errors $\epsilon$ per measured mean give a work error at most $(1+\sqrt2)\epsilon\|(a,b)M^{-1}\|_1$. Vary the gaps over their calibration intervals separately.

This is a charge oscillator strength. A fixed twist of the entire Hamiltonian $e^{-i\theta Z} H e^{i\theta Z}$ preserves every level. The frozen curvature $-D_j$ cancels the level-mixing term $2\sum_{k\ne j}|i[H,Z]_{kj}|^2/(E_j-E_k)=D_j$. The pulse measures an initial response. Calling that curvature a static pressure would miss this cancellation.

## Change the contact rates independently

Multiply each contact exposure by $1+\epsilon w_e$ for one unit of common exposure, keeping the dressed preparation fixed. The derivative of the projected generator is the sum of the contact odd effects with these weights. For the three stationary modes only five of their expectations change. The two active ones each give $(1+D)/2$. The central contact 12 gives $p/2$. Contacts 18 and 2–11 each give $p/4$. These terms include the odd diagonal even when an exchange leaves the component. The central midpoint is at zero and the other four at radius $1/2$ in face pitches.

For radial weights the measured derivative contrast is

$$
 B=w_{1/2}\Delta D+(w_0+w_{1/2})\Delta p/2.
$$

To read gaps directly, prepare equal real superpositions of each adjacent pair of energy modes, with positive $ac$ components fixing signs. After the perturbed exposure, record the mean $Z$ on fresh copies at additional ordinary exposures 0, 1, 2 and 3. Fit both sine and cosine coefficients at the two known gaps. The complex coefficient (cosine plus $i$ times sine) of the prepared line is proportional to its upper–lower coherence. The negative derivative of its phase is the difference in the two diagonal contact responses. Indeed the off-diagonal perturbation of that coherence multiplies the initial population difference, zero for this split. The third line's initial coherences vanish. Compare $\epsilon=\pm10^{-6}$. The reconstructed contrasts agree with the contact prediction within $10^{-8}$.

| Higher preparation minus reference | Common | Active only | Ball weights at 4 | Ball weights at 8 |
|---|---:|---:|---:|---:|
| Matched addresses above | 0.686765 | 0.686765 | 8.495293 | 17.192855 |
| Equal work, endpoint mixture minus middle | 0 | 0.324264 | −0.031835 | −0.015917 |
| Equal kick, half low and half high minus middle | −0.5 | 0 | −6.234098 | −12.541827 |

The [two controls](../ENTROPY.md) use the original mixtures. At equal work $\Delta p=-\Delta D$, so any decreasing radial weight gives a nonpositive response when the magnetic change is positive. At equal kick $\Delta p=-1/2$ and even arbitrary strictly positive rates on the three oblique contacts give a negative contrast. These transfers can be taken as two-sided tangents about the interior reference.

The ball settings use $w(r)=\pi(R-r^2/R)$ at chart midpoints. For the matched addresses the two-radius quotient $(R_2B_2-R_1B_1)/(R_2^2-R_1^2)$ is exactly $\pi\Delta W$. This checks that kernel on booked exposures. Identifying a real lapse variation, proper lengths, the [regional modular first law](../../../../../../experiments/modular_monopole/README.md) and the complete [support and virial balance](../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean) is separate.

## Does modular evolution provide the missing calibration?

On the complete three-mode algebra a faithful stationary reference has a modular generator commuting with $H$. The active term $A$ fails that test. Even restricting to stationary transfers, a nonzero proportionality to $D$ would require equal adjacent log-population gaps, since the values of $D$ are equally spaced. A single positive conversion of the exposure hand instead requires those gaps to have ratio $a/b$. The two conditions are incompatible. The existing $(3,2,1)/6$ reference gives log-population gaps per exposure gap 0.301824 and 2.018587. Its equal-kick entropy slope is 0.143841 nats. The earlier [separate parity reading](../ENTROPY.md) uses a different register. The result leaves open how the physical region and its clocks select the required generator.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.stress
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/source/stress
python -B -m "$p.charge" --verify
python -B -m pytest -q -p no:cacheprovider -W error "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Balance.lean")
~~~

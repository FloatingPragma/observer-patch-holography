# Can an unknown momentum response explain the packet readings?

**The receivers can weigh the guided packet without reading the pulse dial.** They get 3.0992 to 3.1007 in route units from two pairs of opposite launches. Adding the load raises the result to 15.967 to 16.006. No common translation of a fixed free relativistic mixture explains the work and current, even allowing an arbitrary momentum change for every setting and an unknown zero of velocity.

[Binary counters](packet_meter.py) · [Detector controls](test_packet_meter.py) · [Lean inequalities](ChargedBand.lean) · [Source and pulse sequence](../catalogue_balance/IMPULSE.md)

## Read every line

Use the stationary preparation on the Level 202 replica at 79044661257994, `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. A, B and C are 1553752664, 1553752667 and 1553752665. H at 1553752688 keeps its partner. The three random waits retain all eight alternatives. The two load settings are 0 and 8. The clock, held faces and detector controls are as in the [original experiment](../catalogue_balance/IMPULSE.md). The pulse choices follow inspection of those probabilities.

Use disjoint copies for the two odd flags, the two positive quadratures and occupancy at B. Write $E$ for the odd sum and $v$ for the quadrature sum minus $(1+P_B)/2$. The diagonal costs are constant across these phase-only launches, so $K=E-E_0$ measures work. For a mirror pair average the work and take the half difference of currents. In exchange units and pitches per neutral exposure, real initial nearest-neighbour coherence of sum $C$ gives

$$
K=C(1-\cos q),\qquad v=C\sin q,\qquad
m_{\rm guide}=\left(\frac{dv}{dq}(0)\right)^{-1}
=\frac{2K}{K^2+v^2}.
$$

The last equality eliminates the pulse phase for nonzero work. This uses the unit pitch of each allowed hop, common opposite phase steps and the exchange calibration. Units of inertia are action times neutral exposure per squared pitch. The [independent stationary calculation](../catalogue_balance/test_impulse.py) gives $1/C=31/10$ and $1183/74$. The response changes even at zero load when the same receivers [retain a single line](GUARDED_SCALE.md).

## A bound for any rigid kick

Compare word 3 to word 5, separately for both signs. Let the longitudinal momenta in one component be $p,p+d$ in energy units. The positive energies $a,b$ obey $a^2=r^2+p^2$, $b^2=r^2+(p+d)^2$, with fixed transverse and rest contribution $r^2$. Then

$$
(ab)^2-(a^2+pd)^2=r^2d^2\ge0,\qquad
(p/a)d\le b-a\le ((p+d)/b)d.
$$

The upper bound follows by reversing the endpoints. Sum with any fixed nonnegative weights. The same inequalities hold for any convex dispersion with the velocities as subgradients, by the supporting line inequalities. Absorb a positive ratio of velocity and energy calibrations into $d$. With a common velocity offset $u$, the mean work rise $k$ therefore obeys

$$
(v_3-u)d\le k\le(v_5-u)d .
$$

On the positive pair the work rises and $v_3>v_5$. Thus $d<0$ and $v_5<u$. On the negative pair the work also rises and $v_{-3}<v_{-5}$. Its own impulse must be positive and $v_{-5}>u$. But the receivers find $v_5>v_{-5}$. A constant energy offset cancels. No equality of the impulses or of their magnitudes entered. The [Lean check](ChargedBand.lean) proves the tangent, mixture step and mirror contradiction.

## How large a correction would matter?

The table gives simultaneous lower bounds. The velocity column takes the smallest of $v_3-v_5$, $v_{-5}-v_{-3}$ and $v_5-v_{-5}$, using signed currents before averaging.

| Load | Smaller work rise | Smallest velocity separation |
| --- | ---: | ---: |
| 0 | 0.27923 | 0.16113 |
| 8 | 0.05405 | 0.03111 |

Additional errors smaller than half the corresponding bound per endpoint preserve the exclusion. Momentum changes that differ by component, changing weights, transverse impulse, launch-dependent apparatus work or a current distinct from the energy derivative can evade it. The conclusion tests these particular guided readings. It does not exclude an electron on another release.

The counters simulate $2^{33}$ copies per flag at seed 79044661257997. Hoeffding and a union bound over 200 frequencies give radius $h=2^{-15}$ with failure probability below 0.00005. Work errors are at most $4h$ and current errors at most $5h/2$. For inertia take both work endpoints and the stationary point $K=|v|$ if inside, then intersect the two pulse intervals. Bounds cover simulated counting at the calculated probabilities. The sharp, position-recorded and uniform-phase controls resolve no work and return no inertia. Known free mixtures with offset readers and unequal impulses pass the inequality.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.packet_meter"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_packet_meter.py
~~~

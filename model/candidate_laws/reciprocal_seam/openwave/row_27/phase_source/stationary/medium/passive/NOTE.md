# A passive hexagon loses the inverse-range term

**The full static response cancels the change from a pure phase gradient.** The remaining magnetic reading is positive and falls as the inverse cube. If this were the only correction, it would stiffen the wave and give the opposite sign from the [programmed slowdown](../NOTE.md).

[Plan](DESIGN.md) · [Complete 60-word calculation](ring.py) · [Readings and count certificate](ring.json) · [Checks](test_ring.py)

## A sensitive local test

Keep the same driven neutral group at A. At the exterior station let the six owners of a regular face hold one lower, three identical colours and two upper singles. Every permutation has zero total charge. Activate every rim seam with equal **positive** exchange gain. The boundary of the molecule is closed to material exchange. Test a static field during the material comparison. Supply conditional equilibrium at inverse exchange energy one. Neither the temperature nor the approach to equilibrium has been derived from the field step.

The owners compare odd probabilities and the linear change of the current under an infinitesimal phase on the seams. At a held phase they can also read the charge current by the initial change of mean oriented flux per exchange exposure. On separate copies let the matter equilibrate at each phase before comparing currents. The second procedure includes the induced change of the occupations and coherences. In the joint Fourier representation of the commuting electric writes, let $a_e$ be the phase per charge unit on seam $e$. With $S_e(a_e)$ the dressed interchange, use

$$
 H(a)=\sum_e(1-S_e(a_e))/2,\qquad
 \mathcal F(a)=-\log\operatorname{Tr}e^{-H(a)} .
$$

A swap with observed flux increment $q$ carries the phase $e^{iqa_e}$. With $E_e=-i\partial_{a_e}$, the current per exposure is $i[H,E_e]=-\partial_{a_e}H$. We quote the restoring curvature, the negative of the current derivative. For $H'=dH(a+s u)/ds$ at zero, $\rho=e^{-H}/\operatorname{Tr}e^{-H}$, the equilibrium derivative is

$$
 \mathcal F''=\langle H''\rangle-
 \left(\int_0^1\operatorname{Tr}(\rho^{1-t}H'\rho^t H')\,dt
 -\langle H'\rangle^2\right).
$$

The formula follows by differentiating the exponential before taking the trace. The code uses the logarithmic mean of each pair of Gibbs weights, with the continuous value on degenerate eigenspaces. At zero background flux the three settings give

| Direction of added phase | Fixed preparation | Induced subtraction | Net |
|---|---:|---:|---:|
| $1,-1,0,0,0,0$ | 2.053062862 | 2.053062862 | 0 |
| $1,0,0,0,0,0$ | 1.026531431 | 1.026413916 | 0.000117515 |
| $1/6$ on each edge | 0.171088572 | 0.170971057 | 0.000117515 |

The last two settings still agree at a total phase of 0.61, now giving 0.000015126. A finite difference of the full free energy checks the response independently.

## Why the cancellation is structural

For a vertex phase $z_i$ write $G(w)=e^{i\sum_i z_i Q_i(w)}$ on a word $w$. A swap changes endpoint charges by $q,-q$, so adding $z_i-z_j$ to the link phase conjugates the entire generator by $G$. Its equilibrium free energy is invariant. On a single ring it depends only on the total phase $\phi=\sum a_e$. This holds for every positive contact strength and every finite positive temperature. On any fixed finite molecule the analogous statement leaves only the independent cycles.

In particular, the Fourier modes of the magnetic susceptibility $\chi(\phi)=\mathcal F''(\phi)$ are **closed** electric writes. Each closed current on a bounded planar graph has zero total displacement and hence zero dual dipole. In the [retarded source expansion](../LIMIT.md) the inverse-range term couples to the square of that dipole. The single-edge response has it, but no cycle does. A slowly varying vector potential can be removed locally to leading order even when the source has disturbed its fluctuations. This argument concerns an equilibrium function of the phases at one reading. A change of temperature, a distributed gapless medium, an electric response at finite frequency or a different incoming preparation can require further terms.

## The surviving comparison

Hold the exterior ring in the sharp charge order $(-3,1,1,1,0,0)$ during the wait. Preserve its local circulation record for the conditional equilibrium test. This supplies a static response instrument on the arriving field. It assumes that the conditional read leaves the marginal distribution of circulation unchanged. For each harmonic $m$ one may instead compare the [return probability after $m$ turns](../../../../../row_26/vacuum_release/resonant/modular/passive/NOTE.md) and combine the measured harmonics using the calibrated response curve. Neither procedure establishes that a freely evolving molecule implements this conditional instrument.

Let $V=0.07302097$ be the [calibrated variance](../response.json) of a unit circulation and $l_m$ the Fourier coefficients of $\log\operatorname{Tr}e^{-H(\phi)}$. The susceptibility coefficients are $m^2l_m$. The [pure loop result](../LIMIT.md) for $m$ turns contributes another $m^2$, with vacuum visibility $e^{-V m^2/2}$. The parked neutral order adds a source detuning with cosine $1+O(R^{-2})$ and bounded scaled derivatives, since its interaction with a source hop is $O(R^{-2})$ per field step. It leaves the leading term unchanged. At one source and to first order in its rate,

$$
 \partial_\epsilon\langle\chi\rangle=
 \frac{A_s\,3\pi K^2\gamma^2}{32cR^3}
 \sum_{m\in\mathbb Z} m^4 l_m e^{-Vm^2/2}+o(R^{-3}).
$$

The Gaussian permits summation of the estimates in the loop proof. Through degree six their constants grow polynomially in $m$. The remaining Taylor bound grows at most as $C(1+|m|)^8 e^{C|m|}$ before the Gaussian. The sum is approximately 0.000521773, giving $2.16869\,10^{-8}/R^3$ in magnetic curvature per source rate. This is the curvature of the material free energy, before any density, field normalization or exposure conversion. A positive curvature strengthens the restoring sign. In this Fourier convention an incident integrated electric field $U$ shifts $a$ by $+U/\kappa$, and the exchange current is minus the phase derivative. The phase in the exchanged-bra overlap has the opposite convention.

| Range | At comparison 334 | At comparison 392 |
|---:|---:|---:|
| 32 | $6.81460\,10^{-13}$ | $6.81458\,10^{-13}$ |
| 48 | $1.98377\,10^{-13}$ | $1.98377\,10^{-13}$ |
| 64 | $8.32186\,10^{-14}$ | $8.32381\,10^{-14}$ |

These are computed mixed derivatives of static current, including the actual spectator detuning. The calculation uses 128 phase samples and 24 harmonics on either side. The 64-sample coefficient differs by less than $10^{-12}$, and keeping eight turns changes these finite means by less than one part in $10^8$. These checks address numerical sensitivity only.

## Independent sign certificate

Expand $Z=e^3\operatorname{Tr}e^{-H}/60$ in powers of the six swaps. A length $n$ closed exchange history contributes $1/(60\,2^n n!)$ to the Fourier coefficient at its winding, the signed net write on any one rim edge. Every weight is positive. Count histories through length 18 with integers. The first nonzero winding occurs at seven swaps with 2,352 histories of each sign. The omitted total weight is bounded by $3^{19}/(19!(1-3/20))$.

Write $Z=Z_0(1+u)$. The count gives $Z_0<4$ and a sum of absolute Fourier coefficients of $u$ below $b=0.00007$. The nonlinear part of $\log(1+u)$ has coefficient sum at most $b^2/[2(1-b)]$. For $0.07\le V\le0.08$ the maximum of $x^4e^{-Vx^2/2}$ is below 3,200. Even retaining just the two unit windings at seven swaps in the linear term, subtracting the full nonlinear bound leaves a lower bound above $1/50000$ for the weighted sum. The executable checks the rational inequalities. This establishes the sign on the stated equilibrium instrument. A proper delay and bent bearing of a gravitational signal remain unresolved.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.passive
d=model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/medium/passive
python -B -m "$m.ring" --verify
python -B -m pytest -q -p no:cacheprovider -W error "$d"
~~~

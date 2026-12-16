# A fixed appointment measures the spread of a source

**Two pulses can have the same integrated price and the same energy, yet give different predictions at a single rim.** At Inner the two scalar entropy slopes are 10.99585 and 10.33937. The extra input is a quadratic time moment. It can be read from colour signs at **one** appointment without knowing the launch profile.

[E-path action](../row_26/arm_action.md) · [Independent D-path test](difference.md) · [Positive phase comparison](positive_pair.md) · [Unmatched controls](marginals.md) · [Six preparations and scores](moment.json) · [Calculation](moment.py) · [Algebra and detector checks](test_moment.py) · [Response action](../row_26/mark_limit.md) · [Earlier two-moment test](../row_26/mark_dates.md)

## 2a · What C and D compare

Use the same [signed E,D preparation](../row_26/signed_marks.py) at unit load, common hidden sign and real primitive g. Keep the same exterior, equal charges of 1 and 2, zero internal flux and registered alternating turns. These are simulated follow-ups. Supply the launch, orientation of the two sign axes and clock conversion, two continuing records per sweep with \(m_n=1/8+n/N, N=960\). Use fresh copies at a fixed pre-A appointment, sweep 360. Repeat separately at 408 as a check. Taps start at 1542. All support fits with a blank collar inside holders 1342…1745 on each path. The decoder sees neither launch time nor shape.

Use [the earlier sign products](../row_26/mark_dates.md) to read the integrated price M, its first clock moment E and blank probability p. Measure additional products on the same pair of paths. A diagonal score uses the site counting colour 2, zero on blank. For entries i<j of a Hermitian matrix multiply the two Pauli signs by the real entry for XX, by minus the imaginary entry for XY or by the imaginary entry for YX. This gives the matrix on a single 2. The rule follows by exchanging the mark on the two sites. Blank and one-mark amplitudes do not interfere in these products.

One all-X setting covers the real part. Alternate X,Y within each A-cell for imaginary entries inside the cell. For entries across cells choose axes by **one bit** of the zero-based cell index, using the lowest bit where the two indices differ for that entry. Eight such schedules cover 202 cells. Sum products of simultaneously collected scores across E,D, then average. These comparisons require no interaction across the measured separation. The [receipt](moment.json) includes each weighted product mean before blank division. For a given matrix on one path the other uses the two settings for R below. All trials count.

## Which part of the action is fixed?

Write \(F=BA\) for one path's sweep on the single mark, \(R=Re F, S=Im F\) for its Hermitian parts. Set \(U=F\otimes F, J=Im U\). The phase variation of the [discrete response action](../row_26/mark_limit.md#a-response-action-and-its-calibration) gives \(M=-N\langle J\rangle/p\). The action and detector use the ordered branch, with odd phase −i. The quadratic moment sought is \(P_N=(\pi/N)\sum_i m_i^2 h_i^2\), \(h_i=N(g_{i+1}-g_{i-1})/2\). On separate comparisons this follows from the time series of two-pair sign agreements. The new experiment holds the appointment fixed.

Use signed A-cell coordinate X with the first tap cell at zero. For any origin x=X−constant, let
\[
 T(x)=x(S-I)x+x(\sigma_z-\sigma_y)/2,\qquad
 L(x)=(xQ+Qx)/2,
\]
where Q is the difference score from [both directions](../row_26/mark_dates.md#the-decoder). Direct multiplication gives
\[
 F^\dagger T(x)F-T(x)=L(x)+S,\qquad
 F^\dagger L(x)F-L(x)=2S.
\]
For example, on a cell wave \(z^j\) the symbol of S is \((z+1/z-2)/4\), that of Q has upper row \((2S,i(1-1/z))\) and opposite diagonal. Commute x past a symbol by \(-z\partial_z\). The [exact test](test_moment.py) verifies the remaining linear and constant coefficients for every cell.

**The drift equations alone allow any conserved addition.** Fix the response on the two actual tap profiles. Write \(e_j\) for the unit even pair on cell j. The E seed is \(e_0\), killed by \(T_E=T(X)\). The D seed is \((e_0-e_1)/\sqrt2\). Put
\[
 T_D=T(X-1/2)-(3S+I)/4-C,
\]
\[
 C_{jk}=(\delta_{jk}/4+|j-k|/2)(\sigma_x-I)
 +\frac{\operatorname{sgn}(j-k)}{4i}(\sigma_y+\sigma_z).
\]
Then C commutes with F and \(T_D\) kills the D seed. Indeed the second difference \(4S\) applied to \(|j-k|/2\) gives the unit kernel. C is that convolution times \(R-I-S\), with \(4SC=R-I-S\). Use these identities on compact columns and as quadratic forms. No bounded inverse at zero momentum is assumed.

The correction cannot be a finite-range convolution if it must cancel the **vector** left on this D seed. Every such convolution on \(e_0-e_1\) sums to zero over cells. The first two terms of \(T_D\) applied to that difference have nonzero cell sum, \(-(1+i)(1,-1)^T/(2\sqrt2)\). This requirement is specific to the separate D-path construction. It is no restriction on another detector that needs only agreement of measured slopes. For instance on E alone the local operator \(2(T_E R+RT_E)-(4SR-S)\) kills \(e_0\) and has drift \(2(LR+RL)+2\Im F^2\), a different operator identity.

## The prediction

Use \(T=T_E\otimes R+R\otimes T_D\) and \(H=(L(X)\otimes R+R\otimes L(X-1/2))/2\). Then \(U^\dagger T U-T=2H+J\). Let \(v_j=U^{-j}v_0\), with \(v_0\) the product of the two seeds. By [time reversal](../row_26/mark_dates.md#why-the-time-is-recovered), valid also for the shifted cell origin, \(H_{jk}=-(j+k)J_{jk}/2\) in these matrix elements. This matrix element is unchanged for the original unshifted H score used in the receipt, since both choices have the same J and reversal. Since \(Tv_0=0\), translating by k sweeps gives \(T_{jk}=jk J_{jk}\). Thus, for the prepared occupied amplitude \(\sqrt\pi\sum_i g_i v_{i-n}\),
\[
 \boxed{P_N=(m_n^2+1/N^2)M+2m_n(E-m_n M)-\langle T\rangle/(Np).}
\]
The \(M/N^2\) comes from the centred difference of \(m_i g_i\) in [the action polarization](../row_26/mark_limit.md). The rest is the quadratic expansion of that polarization. The measured products fix the extra term without preparing \(m g\).

| Launch | M | E | Measured P | P omitting C |
|---|---:|---:|---:|---:|
| Centred wide | 27.62439 | 13.81219 | 6.907216 | 6.907252 |
| Early and late, plus | 27.62439 | 13.81219 | 6.934193 | 6.934228 |
| Early and late, minus | 27.62439 | 13.81219 | 6.934193 | 6.934229 |

The two separated components at ±1/32 enter with magnitude \(1/\sqrt2\). Their temporal powers are disjoint, so P rises by exactly \(M/32^2\) for either sign. Dropping C passes the two-appointment consistency check and fails the independently measured time series. The error exceeds .00003 in all six preparations. Combined errors below .000015 on each reconstructed moment distinguish the two rules. This is a precision requirement on the final scores, with no shot budget claimed.

**2b · What this determines.** In the [finite source quadrature](../row_26/area_modes.md), the scalar entropy forecast for an enclosing aperture at central label 1/2 is \((2\pi/r)[E-\sqrt{1-r^2}(P_N+M/4)]\). The table gives the two distinct forecasts above at r=1/4. The weighted difference between enclosing apertures cancels the extra moment. A successful difference therefore need not select the correct absolute entropy response. The common field interpretation, proper area at fixed volume and the gravitational coupling remain independent premises.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.action_probe.moment` from the repository root.

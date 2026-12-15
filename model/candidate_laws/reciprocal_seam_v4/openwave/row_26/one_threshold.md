# One return bit per surveyed shell

**Middle can replace a scan of short return times by a single deadline at each radar range.** Combine the fraction of yes answers with the independently measured area at that range. The two profiles determine the first changes of radial geometry and free fall throughout a stationary spherical band. There is no local entropy sign assumption. Area calibration and coverage are essential.

[Predictions](one_threshold.json) · [Calculation](one_threshold.py) · [Independent tilted-ray checks](test_one_threshold.py) · [Short returns on one rim](rim_threshold.md) · [Order and population alternative](order_area.md)

## 2a · What Middle asks

Use the [compact pulse](pulse_curve.md), the same independently calibrated area gain η and the [common static metric](middle_clock.md) for light, clocks and released bodies. Write
\[
 ds^2=-N^2dt^2+dr^2/F+r^2d\Omega^2,\quad
 h=1-r^2,\quad q=\sqrt h,\quad N_0=\sqrt{F_0}=q .
\]
Use horizon units. Middle holds areal radius \(w=3/8\) and times prompt returns on its own calibrated clock. Set \(N(w)=q_w\) by choice of coordinate time on each arm. Compare shells in both directions out to \(u=1/4,v=1/2\). Retain misses. Match the geometry and source across copies, calibrate turnaround and losses and exclude faster alternatives. The source can move in the interior. The response in this collar must be stationary during the comparison.

* Register radius r by measured area \(4\pi r^2\) and radar range by the radial half echo divided by \(q_w\). On the blank the latter is \(\chi=|\operatorname{atanh}r-\operatorname{atanh}w|\). Record its change J at fixed r. Equivalently supply the area profile at fixed radar label, as below.
* Choose a respondent on that shell uniformly in relative solid angle. Ask if the corrected **round trip** along the direct reciprocal path is at most \(2q_w t_0(r)\). No bearing or clock reading is needed at the respondent. Let P be the first change of this binary frequency. Use independent repeats.

Preassign the deadline from one blank ray of impact \(b=1/8\). With \(c(r)=\sqrt{1-b^2 h/r^2}\), both \(t_0\) and the angular separation at threshold are integrals with **positive** measure from Middle to the shell,
\[
 t_0=\int_0^\chi d\chi/c,\qquad
 \Theta=\int_w^r b\,|dy|/(y^2 c(y)).
\]
Middle need not select a narrow launch angle. These are calibration quantities. The driven ray may have a different impact. The blank monotone branch has \(c\ge7/8\), and every interior threshold has a direct neighbourhood of earlier and later arrivals. Use continuity at the two end rims. Paths leaving the tested geometry must not return before the deadline.

| Shell | Blank round trip divided by \(q_w\) | Blank yes | J per T | P per T |
|---|---:|---:|---:|---:|
| Inner | .301393 | .00826161 | .564161 | −.384581 |
| Outer | .321154 | .00186599 | .399983 | −.132400 |

In the increasing reference-time convention, emission at label −.196 gives all deadlines before .126 in the [empty window](../row_27/pulse_window.md). This includes radial returns. Additional apparatus time has to fit too. Delayed responses beyond the deadline need no further propagation for the bit. With small smooth changes every fixed interior setting has slack. The forecast uses \(T=E/(4\eta)\) from the [independent energy](shell_readout.md). The wide and narrow values of ηT are 3.550542 and 7.101083. None sets an echo threshold or enters the inversion.

## 2b · Explicit inverse at fixed areal radius

Take the same first variation δ as in the [two-frame test](three_rims.md). Put \(C=1/(rh),\ m=-r\,\delta F/2,\ n=\delta\log N\). For \(r\ne w\) form \(K=-2bP/\sin\Theta\). This is the change in the scaled half time **at fixed angular separation**. Indeed the blank yes probability is \(\sin^2(\Theta/2)\), and the derivative of optical length with respect to endpoint angle is the tangential momentum b. Therefore the boundary of the yes set moves by \(-K/b\).

The radial optical length element changes fractionally by \(Cm-n\), the tangential one by \(-n\). On the oblique blank path the squared radial speed is \(c^2\) and the optical length element is \(d\chi/c\). At fixed endpoints the path variation vanishes by the geodesic first variation. Hence
\[
 J=\int_0^\chi(Cm-n)d\chi,\qquad
 K=\int_0^\chi(cCm-n/c)d\chi .
\]
The common impact across shells is what allows differentiation of these primitives with no extra ray term. A dot denotes \(d/d\chi\), separately on each side. Thus
\[
 Cm={\dot J-c\dot K\over1-c^2},\qquad
 n={c(c\dot J-\dot K)\over1-c^2},\qquad
 D=-r^2\delta\ddot r_{\rm body}=r^2h\,n'(r)+2r^2m/h .
\]
The last expression is the rest geodesic formula in body proper time. The denominator in the first two expressions is at least \(3/64\).

**No vanishing deadlines are necessary.** Middle alone needs arbitrarily short trips for shells close to w. Instead let Inner handle just \(|r-w|<1/128\) on separate copies, using the same b and its own clock normalized by \(q_u\). Replace w by u in those path integrals. The longest replacement round trip is .320553 or less in reference units. Every scheduled blank round trip, radial included, now exceeds 1/64 since the radial separation is at least 1/128. Differentiation on the replacement interval suffices even though its rays also cross the unmeasured prefix from Inner. The two lapse normalizations differ by a constant, which drops out of D. Match m and D by continuity at the seams. This version still uses one threshold per surveyed shell.

**Test the two profiles** against the integrals above evaluated with \(m=T,\ n=T[C(w)-C(r)]\) for Middle. Use \(n=T[C(u)-C(r)]\) when Inner takes over. The inverse forces \(m=D=T\), hence extra inward acceleration \(T/r^2\) and the shell volume slope \(4\pi T[1/q]_u^v\). This gives equality of the two weighted [enclosing entropy residuals](shell_readout.md), leaving a common additive residual. No vacuum field equation or small-ball sign is used. As in the [squared discrepancy test](rim_threshold.md), zero integrated squared error on a full-support shell lottery suffices by continuity. Use two independent estimates at the same sampled setting before multiplying. A finite list of shells cannot guarantee pointwise equality on an arbitrary smooth profile.

### If the area is given at fixed radar range

Let \(s=\operatorname{sign}(r-w)\). At fixed radar label take A to be half the fractional area change, the change in log radius. Moving back to fixed r gives \(J=-srA/h\). The bit can also be taken at fixed radar label. In that case its converted timing slope is \(K_{\rm radar}=K-cJ\), because at fixed terminal angle the endpoint derivative of length in the radial direction is c. Use the same blank deadlines. In fact
\[
 \delta\log(r/N)|_{\rm radar}=c\,\dot K_{\rm radar}/(1-c^2).
\]
This follows immediately from the optical metric \(d\chi^2+(r/N)^2d\Omega^2\) on either stationary half. Thus **one finite causal bit per radar shell** gives the optical profile. An independent area variation completes it. Alternatively a calibrated [marker population](order_area.md) in the same radar coordinates measures \(\delta\log(N^2r^2)\) after density correction. Add twice the optical profile and divide by four for A. This requires a regular radar coordinate and clock correspondence throughout, including the preparation-dependent density calibration. Without either scale comparison a smooth conformal change equal to one at Middle leaves the optical records untouched.

## Finite resolution and controls

For the Middle-only survey, obtain a mean without differentiating the readings, use increasing dr on each band, \(L=1/8,\ x=|r-w|/L,\ W=140x^3(1-x)^3/L\). Set \(f=-(r^2hW)'\) and
\[
 A_1=(r/b)^2(c^2 f+2r^3W),\qquad
 A_2=-(r/b)^2 c(f+2r^3W).
\]
Substitute the inverse and integrate twice by parts. Boundary terms vanish and
\[
 \int WD\,dr=-s\int (A_1'J+A_2'K)\,dr .
\]
For uniform absolute errors \(e_J,e_P\) on the fixed-r slopes the errors cost at most \(1005e_J+14022e_P\) inside Middle and \(3631e_J+32060e_P\) outside. The code encloses the absolute integrals in 1024 intervals per band. It cancels x before dividing, using \(\sin\Theta\ge .98 bLx/(rw)\) from \(\Theta<.2\). Include clock, area matching, sampling, drive and clearance errors separately. A small mean error does not control local spikes.

Two smooth omissions illustrate why the second comparison matters. Add \(\mu=((r-w)/L)^2\) to m. Adding \(C\mu\) to n leaves every J fixed while P increases by .0266094 at Inner. Adding \(c^2C\mu\) instead leaves every P fixed while J increases by .0082171 at Outer. Tests independently shoot the perturbed rays to the fixed deadline and differentiate the resulting yes frequencies.

The comparison is conditional. The [registered colour timing](../row_27/return_fringe.md) is phase sensitive with unchanged sampling times. It supplies neither a null path nor the proper area of a shell surrounding this source. Stable angular coverage, direct propagation, physical clock and volume calibration, transfer of the weighed source and an unfitted η remain necessary.

Run the module `model.candidate_laws.reciprocal_seam_v4.openwave.row_26.one_threshold` with the repository Python to print the predictions.

# A change of reply direction with unchanged field propagation

**A signed launch and two calibrated receivers resolve a change of relative amplitude on the entropy preparations.** The ratio changes by \(−8.52\times10^{-5}\) after removing a common gain. An extra terminal contact makes the second component visible. Independent charge readings predict the entire change with the same field transfer on both preparations.

[Calculation](angular_ports.py) · [Predicted replies](angular_ports.json) · [Direct charge and field checks](test_angular_ports.py) · [Original incident trials](incident_return.md)

## 2a · Send and receive at two different ports

Use the [joined experiment](../row_26/joined_probes.md) on release `20261203-electric-seams-v1`, Level 202 radius 3000, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive supplies contacts. Use fresh copies of the first cosine dial at ±1/8 on the [nine-colour preparation](../row_26/nested_screen.md). That earlier comparison reads the source using endpoint sector frequencies. The active experiment retains the joint six-colour marginal on HGIFBA and supplies two lowers at D and C. The pilot, holds, transducer, handoffs, aligned write counts and receivers are simulated follow-ups. The charge and field steps take turns.

J is 1549354417, P is 1549354416, V is 1549354372. Names such as J2 give the holder and port. In the [fork field chart](aperture_clock.md) write s and h for the signed face vectors of G3 and H8. The seven joined links in order CB, CD, GI, DG, GH, BF, BA have columns \(0,0,-s,0,s,0,0\). HV has column h. Consequently every stopped electric change on the seven links projects on s alone. At fixed stop a signed first-moment reply after frozen subtraction has just one scale across **any** linear exterior apertures at fixed writes. A source-dependent ratio of these mean replies requires an additional independent contribution. This argument leaves nonlinear statistics and new interventions open.

1. With charges held and V vacant, send the two signs of 48 units of face flux along J2. After one field write the shifts on (GH, GI, HV) are ±(1,−1,0). The other enrolled links have zero shift. Retain all exterior compensating loops. A separate incident control with \(3P0-6V3\) gives the same shifts and a different exterior. The scale 48 compensates the merged face weight 1/48. These are finite kicks.
2. Stop field propagation. Run the [original release](incident_return.md) through nine material writes including waits. At the stop record the terminal charge layout and keep all attempts. **Add one detector contact** H→V through H8 on the [registered neighbour](aperture_delay.md), with every other charge held. This is a separate booked [one-edge comparison](../../SPEC.md#the-local-comparison), outside the repeated seven-edge schedule.
3. Hold all charges again, retaining the electric writes and the stored field pilot. At J2 and P0 read the first outgoing field write. Keep P8 on the second write as a check. Subtract the same launch with all matter held and take half the positive-minus-negative difference of the means. The subtraction removes direct pilot transfer, and the difference removes emission independent of launch sign. No tag is triggered by a reply.

## What the charges predict

Use T for the signed contrast of H-lower minus I-lower before the detector and H for the signed H-lower frequency there. On separate copies these are obtainable even from the earlier [incident table](incident_return.json). Its P0 kick differs on HV, which was held throughout that release. Its seven input shifts agree. Through mark 5 only one lower can reach the two leaves. I has no contact after 5 through 8, and H has none between 8 and 9. Thus
\[
 T=T_9,\quad H=T_8+\Pr(I\ {\rm lower},H\ {\rm not\ lower})_5^{\rm signed}.
\]
The [test](test_angular_ports.py) also sums the interfering charge paths directly to mark 9.

For H charge \(q=1,-3\) the vacancy exchange changes the HV reading by \(-q\). Its probability at initial reading E is
\(p_q(E)=(g\sin\omega/\omega)^2,\ g=\pi/4,\ \omega^2=g^2+[((E-q)^2-E^2)/216]^2\).
The signed HV change is \(X=(3p_{-3}(0)+p_1(0))H\). The field thus receives \(4Ts+Xh\). Calibrate with signed unit fluxes along s and h on held copies. In common electric units the two first taps and the held tap give
\[
 \begin{pmatrix}J2\\P0\\P8\end{pmatrix}
 =
 \begin{pmatrix}1/48&0\\1/3&1/3\\-1/216&1/54\end{pmatrix}
 \binom{-4T/3}{-X/3}.
\]
The first two calibration rows have determinant \(1/144\). The first P8 tap vanishes, so its second tap sees only propagation of the first kick. This gives the held identity \(18P8=P0-20J2\), even before averaging on each frozen-subtracted layout. A further independent launch of ±6 V3 shifts only HV among the eight links. It gives T=0 and strictly negative X for either H charge, so the second direction can be tested independently.

| First cosine | J2 | P0 | P8 | \(P0/(16J2)-1=X/(4T)\) |
|---|---:|---:|---:|---:|
| −1/8 | .0011207304 | .0219072543 | −.0000281863 | .22170630 |
| +1/8 | .0011184879 | .0218618956 | −.0000282146 | .22162111 |

With the added contact idle, X and the ratio change both vanish. A common scalar gain within a trial set cancels. Correct relative gains on held copies. With errors at most ε per corrected first contrast, the ratio error per arm is at most \((1/16+1.23)\epsilon/(.00111-\epsilon)\). Thus ε of \(2\times10^{-8}\) suffices. This is a required resolution, with no achieved copy count.

## 2b · Which direction changed?

The two receiver records distinguish a change of **relative emitted currents**. The field taps, their ordering and both signed propagation columns stay fixed. A source-dependent change in the response to separately calibrated post-release pilots would falsify this fixed transfer. A change in the ratio alone cannot. The stops are local continuing writes on separate aligned legs. There is no measured common elapsed time across the handoffs, incidence against a radial direction, or azimuth of one through-going ray as required by the [two-launch test](../row_26/two_launch.md).

# When the marked colour emits more work

**An equal draw between a one-lap forward gate and a four-lap inverse gate gives all the proposed signs in this experiment.** With red replacing blue at the sender, the gate puts more work into the field. A second clock slows, the released marker moves inward on average, and a signed beam arrives later and turns inward on both launch counts. One and three laps give the same local signs but the beam arrives earlier on one launch. A control with the same added work reverses the turn.

We chose these mixtures to seek those signs. The same exchange law allows the other outcomes. The measurements concern two triggered encounters. Neither the choice of mixture nor a universal gravitational coupling has been derived.

[One-lap identity](../NOTE.md) · [Marker and clock](response.py) · [Readings](readings.json) · [Beam calculation](beam.py) · [Beam readings](beam.json) · [Checks](test_mixed.py) · [Clock and optical transfer](TRANSFER.md)

[Independent timing and the endpoint clock](INDEPENDENT.md) · [Range dependence](../ASYMPTOTICS.md)

## What changed at the two gates

Keep the neutral inventory, stationary or blank preparation, $h=1/3$, $\kappa=18$, record pairing and one free marker step of the [active comparison](../NOTE.md). At each gate draw a signed lap count. Its magnitude $n$ repeats the same full circulation before the central exchange and undoes all laps afterwards. The sign $\epsilon=\pm1$ selects the **common half exchange** $\pi/2$ or $3\pi/2$. The loop direction is unchanged. The initial splitter, its inverse and the colour-controlled exposure $\pm h$ stay fixed. Both output orders enter the reading. The tests compare the [native pulse matrices](../../native.py), keeping the common scalar phase.

The sender at A and receiver at B use the same distribution on **independent** draws. A shared draw would give a different prediction. The programmes are all eight individual signed counts up to four laps, the four fair pairs $(+1,-n)$ and one work control. All contrasts below mean red minus blue at A. No particle mass, field profile fitted to motion, or prescribed acceleration enters.

Write $w_n=4n$. Let $p_n$ be the total probability at magnitude $n$ and $d_n$ its positive probability minus its negative probability. Put $C=\cos h$, $S=\sin h$. For angle $\alpha=w_n B/\kappa$ the local hand factor and pilot current are
$$
 m=C+i S\cos\alpha,\qquad J=\epsilon\,w_n C\sin\alpha/2.
$$
Interchanging the common half exchange preserves $m$ and reverses $J$. It also multiplies the sender's signed channel difference in the [two-exit identity](../NOTE.md#an-exact-two-exit-identity) by $\epsilon$. Thus the added outgoing work including A's one-in-three addressing probability is
$$
 \Delta W=-\frac{6hS}{2\kappa\cdot3}\sum_i d_i w_i^2 .
$$
This is the work of a triggered gate. No energy balance for assembling and operating its controller is inferred.

## One field response gives three local predictions

For lag $t$ at B let $G=G_t(x)$ be the free magnetic response to one electric circulation at A. Let $v(x)$ be excess magnetic variance and $V=0.9641479853$ the one-turn vacuum visibility. The exact change of the receiver's cosine for magnitude $j$, given an addressed sender, is
$$
 X_j=V^{w_j^2}e^{-w_j^2v/(2\kappa^2)},\qquad
 \Delta X_j= S X_j\sum_i d_i[1-\cos(w_i w_j G/\kappa)] .
$$
The added imaginary hand factor and the derivative of the signed current in the incoming magnetic pilot are
$$
 Y=S\sum_j p_j\Delta X_j,\qquad
 J'= \frac{C}{2\kappa}\sum_j d_jw_j^2\Delta X_j.
$$
The receiver's spare gateways also transmit light. Only one of three addresses the colour hand.

* **Clock.** The measured quadrature probability changes by $Y/18$ at a specified site and lag. The fractional slowing coefficient is $-CY/(9h)$ by differentiating the phase at the idle hand $e^{ih}$.
* **Optical response.** The local slowness coefficient inferred from a weak pilot is $-J'/(6h)$ by the [two-count calibration](../../../NOTE.md#a-separate-local-ruler). It describes the change of the local wave coefficient. A transient pulse still requires propagation. For an independent finite pilot, inject opposite unit circulations one count before the second gate. The signed second magnetic reading changes by $-(6h/3)\,(C/2)\sum_j d_j w_j\sin(-6hw_j/\kappa)\Delta X_j$.
* **Motion.** The changed coherence on a hit site of the radius-six packet is $(S-iC)Y$. Keep its diagonal probability unchanged and propagate through the entire triangular step. The code applies the adjoint of that step to the position reader once and evaluates all 352 lags. The independent tests advance the packet directly and compare bond currents. At fixed lag divide the sum over sites by $9\cdot121$. For the uniform lag draw use $9\cdot121\cdot352$. All signs and all lags enter each mean.

The clock and optical coefficients are mixed derivatives in the two independent enabling probabilities at zero. The probability, current and position differences are linear in the product of enabling probabilities. These are computed ensemble means on the specified chart.

## What chooses the sign

At small $G$ the sign of the work and clock slowing is opposite that of $M_2=\sum d_iw_i^2$. The local slowness sign is opposite that of $M_2\sum_j d_j w_j^4 X_j$. A single sign at both ends therefore cannot give all three positive. For the fair pair $M_2=8(1-n^2)$. At $v=0$ the competing optical weights have ratio $n^4 V^{16(n^2-1)}$, equal to 2.7734, 0.7566 and 0.04006 for two, three and four laps. More standing variance suppresses the larger winding further.

For three and four laps the signs persist on the finite packet apertures. Write $x=16G/\kappa$ and $D_n(x)=\cos x-\cos(nx)$. In all recorded packets $|x|<0.104$. For $n=3,4$, $D_n(x)=2\sin((n+1)x/2)\sin((n-1)x/2)$ gives $0\le D_n(nx)\le n^2D_n(x)$ by $|\sin(nz)|\le n|\sin z|$. Thus the receiver's longer lap cannot overcome the short one in the optical sum. The unit-pilot sine obeys the same bound with one power of $n$. A zero field response gives zero signal.

### Standing background at 32 pitches

The table gives means over lags 1 through 352. Positive clock and optical columns mean slower. Negative displacement is inward.

| Programme | Added work | Clock | Local slowness | Displacement in pitches |
|---|---:|---:|---:|---:|
| +1 only | −0.09695 | −4.975 × 10⁻⁶ | −1.014 × 10⁻⁵ | +2.506 × 10⁻¹⁰ |
| −1 only | +0.09695 | +4.975 × 10⁻⁶ | −1.014 × 10⁻⁵ | −2.506 × 10⁻¹⁰ |
| +1, −1 | 0 | 0 | 0 | 0 |
| +1, −2 | +0.14542 | +6.307 × 10⁻⁶ | −1.341 × 10⁻⁵ | −3.175 × 10⁻¹⁰ |
| +1, −3 | +0.38779 | +1.076 × 10⁻⁵ | +5.130 × 10⁻⁶ | −5.418 × 10⁻¹⁰ |
| +1, −4 | +0.72710 | +1.867 × 10⁻⁵ | +3.648 × 10⁻⁵ | −9.397 × 10⁻¹⁰ |
| Work control | +0.38779 | +1.077 × 10⁻⁵ | −3.204 × 10⁻⁵ | −5.421 × 10⁻¹⁰ |

**Work control.** Among 18 equally likely choices take nine $-1$, one $+3$ and eight $-3$. The lap magnitudes and hence the entire passive hand response to any given field agree with the fair three-lap pair. Both have $M_2=-64$, so their added work agrees exactly. Their outgoing channels can differ beyond second order. The optical sign reverses.

On both backgrounds the three- and four-lap pairs move inward **on average** at all nine ranges from 16 to 64. In the standing three-lap case at 32, lag 128 gives $-6.93\times10^{-10}$ and lag 352 gives $+8.14\times10^{-10}$. Of the 352 lags, 262 are inward and 40 outward above a numerical cutoff of $10^{-18}$ pitch. The remaining lags are retained. For the four-lap pair the uniform-lag $-R^2\Delta x$ ranges from $4.11\times10^{-7}$ to $1.16\times10^{-6}$ on the nine standing comparisons. The results do not give a common inverse-square coefficient.

## A signed beam through the emitted pulse

Use the [plane beam](../../../beam/NOTE.md) at row radius 40 with filter width 48. A acts at count zero. S launches at count 0 or 16 across row $j=-40$. At simultaneous launch operate A first. The second encounter is uniform among 2,272,967 face/count slots of the four-charge slab. The aperture at row $j=40$ reads all counts through 352 after launch. The stationary background covers the relevant histories since the greatest slab radius is 79 and $79+352+16<448$.

Use the free incident mark $b_n(x)$ at count $n$ after launch. Replace the current by $J'(G_{n+\mathrm{launch}}(x))b_n(x)$ before propagation. The [calculation](beam.py) sends both terminal aperture weights back through the symmetric free impulse kernel, then sums all contacts using the differentiated centroid and angle. It recovers the original static four-charge beam as a control. Individual events are also checked by forward impulse propagation. Variance comes from the [local clock calibration](../../clocks.json) through the ratio of the measured quadrature contrasts. The blank comparison sets it to zero.

Delay and angle are mixed slopes in the sender and receiver enable probabilities at zero. The detector uses paired counts throughout, with no additional correction from the local hand. The sum includes a divisor $3\cdot2272967$ since all receiver choices carry the optical signal. Positive delay means later. Negative angle turns inward.

| Standing programme | Launch | Delay in counts | Angle in radians |
|---|---:|---:|---:|
| +1, −3 | 0 | −4.147 × 10⁻¹¹ | −2.197 × 10⁻¹¹ |
| +1, −3 | 16 | +3.750 × 10⁻¹¹ | −1.870 × 10⁻¹¹ |
| +1, −4 | 0 | +1.752 × 10⁻¹⁰ | −1.291 × 10⁻¹⁰ |
| +1, −4 | 16 | +5.697 × 10⁻¹⁰ | −1.137 × 10⁻¹⁰ |
| Work control | 0 | −2.009 × 10⁻¹⁰ | +1.107 × 10⁻¹⁰ |
| Work control | 16 | −5.311 × 10⁻¹⁰ | +9.789 × 10⁻¹¹ |

The sign of a local wave coefficient does not fix the centroid of a filtered transient. The records keep every programme on both backgrounds. The launch, mixture, lag draw and exposure remain supplied. This apparatus demonstrates a mechanism with the requested signs on a specified comparison. It does not identify a stationary mass, establish proper clocks, or determine $G$.

From RER with the Collider checkout alongside it run

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
p=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.mixed
d=$(printf %s "$p" | tr . /)
python3 -B -W error -m "$p.response" --verify
python3 -B -W error -m "$p.beam" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
~~~

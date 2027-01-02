# The same two launches under a wider clock calibration

**2a and 2b · OW-26 and OW-27 · bounded opening 1486.** Compare **the same two probes** throughout. On the 312 purchase send from 19 to 40. On 728 send from 40 to 19. Can both free radial probes leave at 0.6 times light speed and arrive with speed left over?

**Yes** if only the two launch preparations constrain the clock gains and the spherical vacuum band. **No** if the same calibration also covers 208 and 832. The extra evidence consists of receipt counts alone under the clock hypothesis. Neither extra preparation needs a probe.

[Measured records](FRONTS.md) · [Detector protocol](TRANSIT.md) · [Two-trip proof](COAST.md) · [Exact replay](scan.py)

## Which records are compared?

At each purchase use the [same first lap and command zero](TRANSIT.md#two-preparations-one-calibration), separately at each priority. Change only the split between donors 3 and 10. At $X=104j$, observers 19 and 40 record $96+12j$ and $216-12j$ receipts. The reader checks both books for all eleven settings at both priorities.

Assume each duration is the observer's fixed gain times the square root of its count, for the same stationary exposure at both stations. Use the [same spherical vacuum geometry assumptions](COAST.md#what-is-held-fixed) on the included preparations. The two areal radii and $\lambda$ are common. Each preparation may have a different nonnegative mass. There is no crossing deadline beyond a sufficiently long static exposure. No absolute gain, calibrated radius, other clock or prescribed mass per purchase enters the optimization.

**Sharp infima of the common launch speed**, in units of light speed. Each row includes the launch pair and the two indicated limits. Including every intervening setting leaves the infimum unchanged. Both crossings require a speed strictly above it.

| Limits of X | Lower endpoint of a bracket of width $10^{-12}$ | Two crossings at 0.6 |
|---|---:|---|
| 312 and 728 | 0.577160056828 | Possible |
| 208 and 832 | 0.652327726577 | Impossible |
| 104 and 936 | 0.713786876740 | Impossible |
| 0 and 1040 | 0.765273444856 | Impossible |

The first row includes the [earlier two-trip result](COAST.md). These are existence statements over compatible calibrations. A measured gain ratio or a fixed deadline can make transmission harder. A missed probe alone is inconclusive.

## Why two additional clock readings matter

After choosing the radial order call the outward launch trial A and the inward one B. These are 312 and 728 respectively when 19 is inside, and swap when 40 is inside. For the limits $104j$ and $104(10-j)$ take E to be the limit on A's side and I on B's side. On E take the outward receiver/sender lapse ratio and on I the inward one, whether or not a probe is sent there.

Write $R_A,R_B,R_E,R_I$ for these respective ratios. The recorded counts give

```math
q=15/11,\qquad p=(18-j)/(8+j),\qquad d=p/q,\qquad R_A R_B=q,\qquad R_E^2=dR_A^2,\qquad R_I^2=dR_B^2,\qquad R_A^2 R_I^2=L=pq.
```

Put $g=1/(1-v^2)$ for the common launch speed v. Success implies $R_A^2,R_B^2\lt g$. It suffices to analyze $g\lt L$ since all the minima below are smaller. Therefore both extreme ratios squared exceed $L/g\gt1$.

In units of the inner radius let the outer radius be k, $x=\lambda r_{\rm inner}^2$, $m=2M/r_{\rm inner}$ and

```math
f(y)=y-xy^3,\qquad D_m(y)=(f(y)-m)/y
```

for the squared lapse at dimensionless radius y. The outward ratio on E gives $f(k)\gt f(1)$ since the mass cancels from the difference. The inward ratio on I forces $x\gt0$, since otherwise $D_m$ is nondecreasing.

Now use **A and I**, with product squared L, in the [comparison along the whole outward path](COAST.md#a-bound-using-the-whole-path). The proof of the lower bound there needs exactly $x\gt0$, $f(k)\gt f(1)$, nonnegative masses and the product. It uses a successful flight on A alone. In particular I need not admit a flight. With $u=\sqrt{3x}$, put

```math
H=(3u-u^3)/2,\qquad t^3=\frac{(L-1)H}{L-H},\qquad G_L(u)=\frac{3L(1+t)}{(3-u^2)(1+t+t^2)} .
```

This forces $g\gt G_L(u)$. All four values of L exceed $3/2$, the condition used for $u\lt t\lt1$. The [unique minimum proof](COAST.md#the-unique-minimum-and-its-realization) therefore applies unchanged. It finds $u_\ast$ where $h(u_\ast)=h(t)$ for $h(z)=z^2(2+z)(1-z)/(1+z)$. The replay brackets that root between the opposite monotone branches of h, bounds each cube root outward by rationals and checks the table by squaring the candidate speeds.

## One geometry attains the bound as an infimum

Take $u=u_\ast$, $x=u^2/3$ and $k=1/u$. Then f increases up to k. Use zero mass on I and choose the gain ratio to match that preparation. At a different purchase let w denote its squared **outward** lapse ratio divided by that on I. With the gains fixed, w is just the outer/inner receipt quotient divided by its value on I. These quotients vary monotonically across the scan. They give $w=1,d,L,p^2$ on I, B, A and E respectively.

For every included setting use

```math
m(w)=\frac{(w-1)f(1)}{w-H}.
```

This is nonnegative and strictly below $f(1)$ for every finite $w\ge1$. The band stays static. Substitution gives $D_m(k)/D_m(1)=wD_0(k)/D_0(1)$. Choose each exposure parameter from the duration at one station. The other duration then follows with the same gain as on I. A common increase of the gains allows any finite crossing times.

On A this is the optimizing mass in the two-trip calculation, with maximum squared lapse relative to launch exactly $G_L(u_\ast)$. On B write $b=m(d)$. For $1\le y\le k$,

```math
\frac{D_b(y)}{D_b(k)} \le\frac{1-x-bu}{2/3-bu}=1+\frac{1-u^2}{2-3bu},\qquad bu=\frac{2(d-1)H}{3(d-H)} .
```

The bound uses $y^2\ge1$ and $1/y\ge u$. For all four rows the [rational check](scan.py) puts this bound strictly below $G_L(u_\ast)$. Thus both crossings are possible for every $G_L(u_\ast)\lt g$ on this geometry. At equality the outward probe stalls at an interior maximum.

**Smallest comparison at 0.6.** If the radial order is known, add just I at 832 when 19 is inside or 208 when 40 is inside. At this speed $g=25/16\lt q^2$, so $R_A\gt1$ already forces $f(k)\gt f(1)$ without E. The same exclusion follows. Adding only E leaves the first row's construction available by the mass formula for larger w. If the order is unknown, either single addition therefore leaves one order possible. Adding both excludes both orders. Additional settings between 312 and 728 never suffice in this comparison.

## One power of the count for eight observers

**An additional prediction before choosing a radius.** Suppose all eight complete durations have the form $c_i N_i^\beta$ with fixed station gains and one unknown positive exponent. On these records the vacuum description fixes $\beta=1/2$. For two pulses on a repeatable path from 21 to 38, the received/emitted interval ratio at 312 must then be **7/6 times** that at 728. For two free oblique rays between those shells the ratio of the arrival and emission angle sines must change by that same factor, by the [angular relation](README.md#what-to-test-with-light-and-a-released-probe). The observations at 21 and 38 are additional checks of the same calibration.

For these placements the [signed books](fronts.json.gz) give $N_i=a_i N_{19}+b_i N_{40}$.

| i | 19 | 8 | 21 | 10 | 3 | 38 | 23 | 40 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $a_i$ | 1 | 3 | 9/8 | 55/24 | 7/8 | 3/8 | 0 | 0 |
| $b_i$ | 0 | 0 | 3/8 | 7/8 | 55/24 | 9/8 | 3 | 1 |

Use just 19, 40 and 38 at any three distinct settings. Squared durations have rank at most two because $F_i^2=1-\lambda r_i^2-2M/r_i$ and the exposure parameter is common. After removing gains and dividing each column by the first row, the three rows are $1,t^s,(a+bt)^s$ where $t=N_{40}/N_{19}$, $s=2\beta$ and $a,b$ are the positive coefficients at 38. The slope of the third against the second is $b(b+a/t)^{s-1}$. For $s\ne1$ this is strictly monotone, so the three columns are independent. Thus only the square root survives within the power family. This uses the [earlier rank argument](README.md#a-test-of-the-clocks) on an individual book. The paired counts at 21 and 38 are 216 and 252 at 312, interchanged at 728. This gives the pulse prediction.

**All eight fit at the sharp speed limit.** In the construction above write $N_i=D^2 C_i(f(y_i)-m)$ where $C_i=1/(y_i c_i^2)$, using inner-radius units for the common exposure parameter D. For each additional observer take

```math
C_i=a_i C_{19}+b_i C_{40},\qquad f(y_i)=\frac{a_i C_{19}f(y_{19})+b_i C_{40}f(y_{40})}{C_i}.
```

The right side lies between the endpoint values. The increasing f on this band gives a fixed radius and hence a fixed gain at every station. This proves the same infima for all eight whole-duration clocks. Equal radii are permitted, including 8 with 19 and 23 with 40. The argument concerns these placements and durations only. It supplies no intermediate dates, angular locations, flight routes through the other six stations or response to moving a donor.

## A flight test allowed across the entire scan

Use **0.8** on both launch trials. The construction permits this speed. Apply the [three-request protocol and flat comparison](TRANSIT.md#a-protocol-on-the-two-local-clocks), with $\Gamma=5/3$, $g=25/9$. A successful pair forces **each** radial time T in local light times to exceed $T_0(R)$ by more than **0.000024**. Here $T_0$ uses the new launch speed, with its continuous value $1/v$ at $R=1$. Both flights must cross without a stop. They need not both go uphill.

To see this, apply the [endpoint argument](TRANSIT.md#a-uniform-separation-from-that-control) to E and I. Use $b_0=L/g=243/220$ as the lower bound on their squared ratios. It gives $x\gt0$ and $x(k-1)^2\gt(b_0-1)^2/(b_0^2+b_0+1)$. Along each actual flight A or B, the ratio $F^2/F_{\rm send}^2$ lies above $q^2/g=81/121$ by concavity and the two endpoint tests, and below g by passage. Thus $F_{\min}^2/F_{\max}^2\gt z=q^2/g^2$. The same optical-coordinate argument gives the curvature and delay bounds

```math
\kappa=z\frac{(b_0-1)^2}{b_0^2+b_0+1}=\frac{385641}{486749725}, \qquad T-T_0(R)>\frac{\kappa z}{12(1-z)^{3/2}}>0.000024 .
```

The second bound uses that the derivative of the time integrand with respect to log lapse is at least $z/(1-z)^{3/2}$, including on a downhill flight. At the sender with the larger R, the half round trip times the backward component of release acceleration exceeds $\tfrac12\log q+\kappa/2\gt0.155$. Either sender may be the one to check. A [separate oblique comparison](TRANSIT.md#predicting-a-bearing-and-a-clock-reading-on-the-same-messages) at this speed requires the product of arrival-to-launch sine ratios to be at least $12/7$. Two successful trains with both launch sines at least 0.77 are excluded.

**Evidence boundary.** The extra settings are real entries of the same receipt archive. The clock rule, spherical metric and free trajectories are hypotheses. The speed test asks whether the *same* calibration survives those additional comparisons. It does not determine a mass per purchase or a gravitational coupling. The two-trip delay prediction at 0.6 should be used only on its narrower domain.

Run **python3 -IBS scan.py** here for the book checks, bounds, both radial orders and the 0.8 predictions.

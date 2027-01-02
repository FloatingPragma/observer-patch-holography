# A tangent launch tests two possible sources of gravity

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** On the stationary clock proposal, one of two observers must see a light ray launched tangentially turn **away from the other sphere** at launch. Test 40 on purchase 728 and 19 on 312. This prediction uses neither a source assignment nor a value for the cosmological term.

If the net spending fraction at 3 carries the mass with a positive fixed conversion and a constant baseline, the prediction at 40 already follows at **660**. At 659 either direction is possible. For the fraction at 10 test 19 on **380**, with 381 as control. These are thresholds of the implication. The direction in a particular geometry need not change at those thresholds.

[Plan](TANGENT_PLAN.md) at [b1551f4a55](https://github.com/FloatingPragma/observer-patch-holography/commit/b1551f4a55dfc469e2b7298e2c0156791dd4c7db) · [Native records](tangent.json.gz) · [Acquisition](acquire_fronts.py) · [Exact replay](tangent.py) · [Earlier angle bounds](OPTICS.md)

## A source reading with the endpoint books withheld

Take the cleared opening on command, shift and route zero and thresholds 113 and 118. Each purchase gives X units to 3 and the rest of 1040 to 10. Use 104 purchases with the same grants in succession, clearing after each without resets. Compare within each priority. In all 28 blocks the eight observers complete whole turns at the [predicted period](CYCLES.md#why-104-works). A fresh native run reproduced both priorities and worker traversals. The first five purchases of each block agree with the [earlier archive](TWO_CUTS.md). This checks 2,912 purchases, counting a traversal reversal as a repeat.

At 8 and 10 count receipts from 3. Each count is one third of the issues at 3. Sum payments back to 3 to get its receipts. Thus the two neighbours measure the [net fraction](CYCLES.md) f without seeing 3's grant or the endpoint records. The replay recovers X from f and predicts the totals at 19 and 40,

```math
X=\frac{60216f}{104-87f},\qquad N_{19}=9984+12X,\qquad N_{40}=22464-12X .
```

All 14 settings pass at each priority. In particular 520 and 521 give $(16224,16224)$ and $(16236,16212)$ respectively. The [first purchase](HIDDEN.md) gave identical endpoint records. The following tests use matched whole blocks only.

## Measurements still required

Keep fixed areal radii and station gains through the comparisons. In each stationary trial take the ratio of proper durations at the two endpoints to be their gain ratio times $\sqrt{N_{19}/N_{40}}$, on a common interval. Assume the [static spherical vacuum band](../../../experiments/tidal_shape/BAND.md) with local light speed one, common $\lambda$, variable nonnegative mass M and

```math
F^2=1-2M/r-\lambda r^2>0,\qquad dl=dr/F .
```

For supported stations the rate ratio is the ratio of F. Match the radial frames, the stations, the blocks and the probes. No rate for an individual payment is used. At each test station measure these readings independently.

* Survey the fractional change of areal radius per outward proper length, $h=\partial_l\log r=F/r$, using neighbouring transverse markers as in [the local survey](SWEEP.md).
* Release a probe at rest. Measure its initial **inward** radar acceleration A in local proper units. The [release calculation](RELEASE.md) gives $A=F'(r)$. Form $Y=A/h$.
* Launch a freely travelling light ray tangent to the sphere. Nearby supported observers measure its outward radial direction cosine u against local distance L along the ray. Form $P=(du/dL)/h$ at launch. Positive P turns toward larger spheres.

The two dimensionless readings satisfy

```math
P=1-Y,\qquad 1+2Y=\frac{1-3\lambda r^2}{F^2}.
```

Indeed the conserved impact parameter is $r\sqrt{1-u^2}/F$ and $dr/dL=Fu$. Differentiation away from tangency gives $du/dL=(1-u^2)(h-A)$. At launch, with affine parameter w, energy E and angular momentum J, the radial null geodesic equation gives $d^2r/dw^2=J^2(1-3M/r)/r^3$, $dr/dw=Eu$ and $dL/dw=E/F$. This gives the same relation at tangency, including zero turn for a circular ray.

These are local tests of initial motion. They require angular and distance registration close to launch. Inferring both A and P from a fitted metric could not test their connection.

## Why three decides the direction

Write $\phi_i=r_i-\lambda r_i^3$. Select H with smaller $\phi$ and call the other station K. The two values must differ because the clock ratio changes. Let $p=\phi_K/\phi_H\gt 1$ and $D=1-2M/\phi_H\in(0,1]$. Compare the ratio $N_K/N_H$ on the test block with its value on the reference block. Their quotient q satisfies

```math
q=\frac{1+(p-1)/D_{\rm test}}{1+(p-1)/D_{\rm ref}},\qquad \frac1{D_{\rm test}}\ge q+\frac{q-1}{p-1}.
```

This follows by writing $F_i^2=(\phi_i-2M)/r_i$ and cancelling gains and radii. If H is 40, use reference 13 and test 728. If H is 19, use reference 1027 and test 312. Both give **q equal to three**.

At H set $G=(1-3\lambda r_H^2)/(1-\lambda r_H^2)$. Then $1+2Y=G/D_{\rm test}$. If $\lambda\le0$, H is inner and $G\ge1$. For $\lambda\gt 0$ write

```math
s=\sqrt{3\lambda}\,r_H,\quad m(s)=s(3-s^2)/2,\quad G=\frac{3(1-s^2)}{3-s^2},\qquad p\le1/m(s).
```

The last bound uses the maximum of $\phi$ at $s=1$. H cannot be at that maximum. For $0\lt s\lt 1$ it is inner. Here $G(3-m)-3(1-m)=3s(1-s)(3+s)/(3-s^2)\gt 0$. For $1\lt s\lt \sqrt3$ it is outer, and $|G|m/(1-m)=3s(s+1)/((s-1)(s+2))\gt 3$. Substituting the bound on p now gives the following strict alternatives on the selected trial.

| Location of H | Release | Tangent launch |
|---|---:|---:|
| Inner | $Y\gt 1$ | $P\lt 0$ |
| Outer | $Y\lt -2$ | $P\gt 3$ |

Thus the ray starts away from the opposite sphere in either case. Observing a turn toward it at **both** specified launches excludes the joint assumptions. If only the local readings are available, $0\le P\le3$ at both also excludes them. A missed signal alone decides neither.

For the reference 13 comparison in isolation, replacing 728 by 727 puts q below three. Set $\lambda=0$, $r_H=1$, $r_K=10^5$ and zero reference mass. Choose the gains at the reference and solve the ratio equation for each test mass. At 727 the resulting $1/D$ is below three, and at 728 it exceeds three. This control covers that restricted range. It would give negative mass at X zero. The next control covers the entire scan.

## Locating the threshold from the source

Now assume mass changes are a positive fixed multiple of changes in f. This selects H as 40 since the ratio $N_{19}/N_{40}$ increases with X. As in [the complete turns](CYCLES.md#which-source-can-fit), set

```math
z=(X-520)/520,\quad a=5/13,\quad b=145/338,\qquad M=M_0\frac{1+c z}{1+b z},\qquad b<c\le1.
```

Indeed f is proportional to $(1+z)/(1+bz)$, and the upper bound on c uses nonnegative mass at **X zero**. Put $v=(b+a)/(b-a)=55/3$. Substitute the mass into the [clock ratio](AMPLITUDE.md#the-interval-from-the-records) and match the two linear factors. This gives

```math
p=v\frac{c-a}{c+a}\le p_{\ast}=\frac{220}{27},\qquad \frac{1}{D}=\frac{v-1}{p-1}\frac{1+bz}{1-az}.
```

To bound $|1+2Y|$ from below, minimize $|G|/(p-1)$. Let $s_0$ be the smaller positive solution of $m(s_0)=1/p_{\ast}$. For nonpositive $\lambda$ or $0\lt s\le s_0$ we have $G\ge G(s_0)$ and $p\le p_{\ast}$. For $s_0\lt s\lt 1$ use

```math
\frac{G}{p-1}\ge\frac{Gm}{1-m} =\frac{3s(1+s)}{(1-s)(s+2)},
```

which increases. On the outer branch the absolute value exceeds three by the previous calculation. Thus the sharp lower bound is

```math
|1+2Y|\ \ge\ \frac{468}{193}G(s_0)\frac{1+bz}{1-az}.
```

Choose units with $\lambda=1/3$, $r_H=s_0$ and $r_K=1$. Take $c=1$ and set $2M_0=\phi_H(1-193/468)$. This attains the bound throughout. The band is static since D is positive and $\phi$ increases to its maximum. Choose the gain ratio at balance. The identities give all other ratios. The other six stations' [values of the radial function](BEARINGS.md#why-the-readings-are-linked) are weighted averages of the two endpoint values, so these too can be realized on this branch.

The reader brackets $s_0$ between 0.082 and 0.08201. The bound increases with X, lies below three at 659 and exceeds **3.0038** at 660. Thus at 660 either $P\lt -0.0019$ or $P\gt 3.0019$. At 659 the attaining example turns toward the other shell. Setting $\lambda=0$ with the same $\phi$ values, masses and adjusted gains gives $G=1$ and an inward turn away at 659. Reflect the two ends and replace X by $1040-X$ for the source at 10.

**An experimental margin.** At 728 the bound exceeds 3.342. A reading of P between zero and three with absolute error at most 0.17 there would exclude the proposed source at 3 under the common assumptions. The reflected test uses 312. This margin assumes the exact duration ratios. Include clock errors separately if those ratios are estimates.

These conditional predictions use the actual counts and an assumed physical calibration. The books do not measure these launches or releases. An assignment of elapsed readings must also respect [the ordering of the transfers](RENEW.md). No value of Newton's constant or normalization of mass is inferred here.

Run **python3 -IBS tangent.py** here. For a byte comparison with the native service run **python3 -B acquire_fronts.py --tangent** with the law's dependencies.

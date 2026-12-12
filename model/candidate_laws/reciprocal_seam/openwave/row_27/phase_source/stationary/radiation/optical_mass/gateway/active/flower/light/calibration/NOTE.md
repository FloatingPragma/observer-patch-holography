# Can the clocks predict the optical strength?

**Yes, with a common ticket law and a calibrated finite menu.** Two programmes give the same outgoing work, leading clock loss and leading marker impulse. Both give the four signs in the [light comparison](../NOTE.md). Yet one predicts a far slowness per clock loss of 130.276, the other 65.101. A colour comparison at the first arrival distinguishes them. Neither normalization comes from the weighing.

There is a separate exact test. **No menu of at most 32 equally likely receiving tickets gives a far ratio of two** on the seven-face c5 plane, whatever the winding magnitudes or orientations. The result permits repeats. A necessary imbalance for arbitrary finite weights is given below.

[Clock inverse and beam replay](clock.py) · [Predictions](readings.json) · [Rational visibility bound](bound.py) · [Two-exit tests](test_clock_calibration.py) · [Spectral check](test_bound.py)

## A matched change of the instrument

A and B independently draw from the same list. Keep the gateway count $D=3$, $h=1/3$, $\kappa=18$, $S=\sin h$, $C=\cos h$ and the [two-exit contact](../../NOTE.md) fixed. Write $p_j$ for the total weight of $+j,-j$, $d_j$ for the difference, $w_j=4j$ and $V$ for the shaped blank visibility. The ticket sign chooses the common exchange. The optical ratio below concerns the leading horizontal limit with the order of limits of the [axis proof](../../AXIS.md) and the long-wave calibration of [the propagation operator](../NOTE.md#from-two-local-readings-to-a-propagation-operator). It requires nonzero leading clock loss.

Start with 16 single forward and 16 double inverse tickets. Reverse four singles and one double. The signed second moment $m_2=\sum_j d_jw_j^2=-24$ stays fixed since $4\cdot1^2=2^2$. So do all unsigned weights. The change was chosen to preserve these readings. No target light ratio enters the choice.

| Counts in order $+1,-1,+2,-2$ | A work | Far $R L$ | Far $R^2$ times impulse | Far $N/L$ |
|---|---:|---:|---:|---:|
| 16, 0, 0, 16 | 0.581679 | 0.0420499 | −0.0000553093 | 130.276 |
| 12, 4, 1, 15 | 0.581679 | 0.0420499 | −0.0000553093 | 65.101 |

Indeed the work depends on $m_2$, and the leading clock and impulse depend on $m_2\sum p_j w_j^2 V^{w_j^2}$. The ratio for the same draw law is
$$
 \frac{N}{L}=B_0
 \frac{\sum_j d_j j^4 V^{16j^2}}{\sum_j p_j j^2 V^{16j^2}},
 \qquad B_0=\frac{64D\,16}{4\kappa S}.
$$
If the ends use different laws, only the **receiver** weights enter this ratio. It is independent of the sender's nonzero $m_2$. A programme with $m_2=0$ loses the leading signal under test.

For the finite [beam schedule](../NOTE.md#one-time-and-bearing-from-the-same-trace), both give inward marker impulses at radii 16, 32, 48 and 64. Keep the same aperture, the endpoint hand correction and both independent appointment draws. The table gives rate derivatives.

| Programme | Near and endpoint hand loss at launch | Endpoint delay | Bearing |
|---|---|---:|---:|
| Original | 0.0018594 and 0.0010077 | +25.936 | −0.35373 |
| Exchanged | 0.0018815 and 0.0010109 | +12.684 | −0.19857 |

## Independent clock readings

Use the same seven-face receiver. Each stop is one encounter on fresh copies. Read the two colour quadratures and take the [idle-corrected hand loss](../../../mixed/TRANSFER.md#what-the-observers-compare) with both exits retained. No light or work measurement enters the inverse.

1. On calibration copies make $m$ unsplit point loops at the receiving centre one paired record before the encounter. The [original-order full word](../../word.py) returns its stocks and writes four units on the inner face. The incident shaped field is $-8m$ since $(HF)_{00}=6$ for the triangular Laplacian $H$ and $F=8I-H$. Compared with no launch, the reading is
   $$
     P_m=\frac{SC}{Dh}\sum_j b_j[1-\cos(16mj/9)],\qquad b_j=p_j V^{16j^2}.
   $$
2. Instead use the red-minus-blue source at A. At a specified B count and separation let $G$ be the single-unit transfer with the seven-face shape at both ends. The hand gives
   $$
     L(G)=-\frac{CS^2}{D^2h}\sum_{i,j}d_i b_j[1-\cos(16ijG/\kappa)].
   $$
   For the exchanged list minus the original the difference is exactly
   $$
     \frac{CS^2}{8D^2h}\sum_j b_j[1-\cos(16jG/\kappa)]^2.
   $$
   Thus the leading quadratic agreement hides a positive fourth-order contrast.

For these two windings use $m=1,2$ and the first paired arrivals at $(3,0),(3,-1)$, with $G=1/3,1$. Solve the first two linear equations for $b$, then the second two for $d$. The second system is nonsingular. If $x=1-\cos(16G/\kappa)$ and $y=4x-2x^2$, its column ratio is $4-2(b_1x^2+b_2y^2)/(b_1x+b_2y)$. The larger $G$ has both $x,y$ strictly above both values for the smaller $G$. Recover $V$ by $\sum b_j/V^{16j^2}=1$. The [replay](clock.py) predicts the held hand reading after two counts at $(4,0)$ and both optical ratios from those inputs.

| Programme | First at $(3,0)$ | First at $(3,-1)$ | Held at $(4,0)$ |
|---|---:|---:|---:|
| Original | 0.00003890213 | 0.00025612306 | 0.00000049806259 |
| Exchanged | 0.00003904770 | 0.00026660055 | 0.00000049808510 |

The larger first-arrival separation in hand readings is $1.04775\cdot10^{-5}$ per paired appointment. The [tests](test_clock_calibration.py) independently integrate both complex exits. These are ideal means. The small visibility of the double winding makes recovery sensitive to errors.

### Any known finite cutoff

For windings up to $J$, the point readings for $m=0,\ldots,J$ evaluate a polynomial of degree at most $J$ in $\cos(16m/9)$ using $\cos(jx)=T_j(\cos x)$. These nodes are distinct since $\pi$ is irrational. This identifies every $b_j$. For the active readings use $G=0$ and the leading arrivals at $(n+2,0)$ for $n=1,\ldots,J^2$. The first nonzero transfer there is $G_n=h^{2n-1}$. Indeed the first kernel is $-hHF^2$, and each subsequent free recurrence contributes one additional $-h^2H$ to the highest degree. Only one shortest walk reaches the indicated address. Lower powers cannot reach it.

Thus the active readings evaluate a polynomial of degree at most $J^2$ on distinct nodes $\cos(16G_n/\kappa)$ and 1. Let $s$ be the largest $j$ with $b_j>0$. After subtracting all already recovered larger sender windings, the harmonic of order $is$ gives $d_i b_s$ up to the known prefactor. Descend from $i=J$ to 1. This identifies the sender's signed shares. Predicting the receiver's signed shares this way needs the common law hypothesis. A different receiver law requires a separate calibration with that instrument sending. Exact interpolation supplies no uniform noise tolerance as $J$ grows.

## A necessary orientation bias

Put $t=2/B_0=\kappa S/(128D)$ and let $r$ be the least positive receiving winding present. The target $N/L=2$ would require
$$
 |r^4 d_r-t r^2 p_r|
 \le (1-p_r)\max_{j>r}(j^4+t j^2)V^{16(j^2-r^2)}
 \le 0.0009(1-p_r).
$$
For $r=1$ and $p_1=1/2$ the nominal visibility gives $|d_1/p_1-0.01533725|\le0.00077138$ to printed precision. This is a requirement on the orientations, independent of any source price.

The [rational certificate](bound.py) gives $V<0.815$ below. Also $0.015<t<1/64$ by the sine series. Since $j^2-r^2\ge2j-1$, the tail envelope is bounded by $(j^4+j^2/64)0.815^{16(2j-1)}$, decreasing for $j\ge2$ and below 0.0009 at two. Multiply the inequality by the number $M\le32$ of equal tickets. If the integer $Md_r$ is nonzero, the left side after multiplication is at least $1-M/64\ge1/2$. If it vanishes then $Mp_r\ge2$, giving a left side above 0.030. Both exceed $0.0009 M$. This proves the exclusion for these menus. It does not exclude an isolated equality with arbitrary weights.

### Visibility without numerical integration

For $f=F\delta_0$, the c5 plane gives $-72\log V=\langle f,\sqrt{H/(1-H/36)}\,f\rangle$. The triangular spectrum is in $[0,9]$. At stiffness $x$ put $z=1-x/9$. Lower bound the spectral function by
$$
 3(1-z)\sum_{i=0}^{31}\binom{2i}{i}(z/4)^i
 \left(1+x/72+3x^2/(8\cdot36^2)\right).
$$
Both factors truncate positive reciprocal-square-root series. Use continuity at $z=1$. For each required moment apply $9I-H$ with central weight three and neighbour weights one. Dividing by nine per step computes the powers of $z$. Through degree 34 the exact lower mean exceeds 14.75. The sixth exponential partial sum at minus this mean divided by 72 is already below 0.815. A [periodic chart check](test_bound.py) reproduces the polynomial mean independently.

These calculations concern the regular plane and the commissioned rate derivatives. No archived field preparation enters. The clock inverse uses the same law at both ends and tests its optical normalization. It leaves the instrument selection, physical units and universal coupling open.

Run from RER with the adjacent Collider checkout.

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
p=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.flower.light.calibration
d=$(printf %s "$p" | tr . /)
python3 -B -W error -m "$p.bound"
python3 -B -W error -m "$p.clock"
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
~~~

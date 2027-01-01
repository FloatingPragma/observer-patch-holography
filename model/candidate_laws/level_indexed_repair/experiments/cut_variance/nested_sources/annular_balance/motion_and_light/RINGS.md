# A direction returns to the observer

**2b · Conditional test of the area premise.** A direction is passed
around a ring. At the end the starting observer compares it with
the original. On the weak static spherical branch this turn predicts
the same [four-marker contrast](CHORDS.md) as the motion and light
records. It can test the proposed entropy reading without first fitting
a force, a gravitational clock rate or the conversion from entropy to
area.

## Which turn?

Use a common static spatial interpretation of the comparisons. Let
$s$ be proper radial distance in that account and $R(s)$ the areal
radius. In an equatorial plane the spatial line element is
$ds^2+R(s)^2d\phi^2$. Follow one circle in increasing azimuth.
Each local frame uses the outward radial direction and forward tangent.
Along the circle the radial unit vector has covariant derivative
$R'(s)$ times the tangent per radian. A spatially parallel direction
therefore turns through $-2\pi R'(s)$ relative to that frame.
Choose the branch continuous from the flat reference. The returned
angle in **turns** is $1-R'(s)$.

The required experiment compares a preserved physical direction at
successive neighbours, with the motion of the carriers corrected.
It needs correspondence of stationary frames and evidence for
spatial parallel transport, including the comparison at the starting
observer between departure and return. A frame arbitrarily reset
to the radial direction at each handoff would erase the effect.
Transport computed using the fitted gravity model cannot test that
model independently. A mere relabelling of intermediate frames cancels
on closing the loop. A measured rotation need not cancel.

[Two local speeds](TWO_SPEEDS.md) give a second way of reading the spatial turn
without carrying an orientation standard.

## From a turn to a fixed-volume variation

Compare matched preparations to first order around a flat reference.
Use any radial labels $x$ giving $s=R=\ell x$ at the reference.
Freeze the reference unit $\ell$. Let $u=\delta R/\ell$ and
$q=\delta(ds/dx)/\ell$. The change $h$ of the turn is
$q-du/dx$. At a marker $x$ the changes of area and enclosed
spatial volume are

$$
 \frac{\delta A}{\ell^2}=8\pi x u(x),\qquad
 \frac{\delta V}{\ell^3}=4\pi\int_0^x(2z u+z^2q)\,dz .
$$

Hence for $\beta=(-\delta A+2\delta V/(\ell x))/\ell^2$,

$$
 x\beta(x)=8\pi\int_0^x z^2 h(z)\,dz .
$$

The centre is regular here. A relabelling adds any smooth shift to
$u$ and its derivative to $q$. Both $h$ and $\beta$ are unchanged.
Subtract the two ends of each band before combining them. All
interior contributions below the first marker cancel. With the
[weights and signs](CHORDS.md#the-comparison-four-markers-buy)
of the same survey the prediction is

$$
 Q_{\rm turn}=2\sum_i\frac{w_i}{\Delta_i}
       \int_{x_i}^{x_{i+1}} z^2 h(z)\,dz
       =2D(f_L)-D(f_M).
$$

The left side uses angles and reference radii only. Dividing by
the outer radius label removes even a common rescaling of those
labels. Their ratios must still be measured. The right side has
independent pilot, probe and light requirements. A bias in $h$
bounded by $e$ in a bin $[a,b]$ adds at most
$2|w_i|(b^3-a^3)e/(3\Delta_i)$ to the error in the left side.
For a midpoint observation include $L(b-a)/2$ in $e$ if the
variation per unit radius is bounded by $L$. Point samples alone
cannot certify the integrals.

## What would distinguish two choices of records?

On opening 1500 the one active boundary in each of backgrounds 7 and
5 gives the opposite survey signs in [CHORDS](CHORDS.md) if its
entropy response really is proportional to the fixed-volume area
response with positive gain and negligible residuals. One can now
test those signs using the turn alone. Compare the same marker,
loop and preparation before refining the shared record. If a later
report erases the entropy slope at that boundary, the refined
choice predicts zero there. A resolved nonzero turn contrast would
exclude that zero prediction. Agreement on the sign alone cannot
establish proportionality.

A light polygon requires a separate check. For lapse $N$,
optical radius $C=R/N$ and optical radial interval $d\chi=ds/N$,
the optical turn is $1-dC/d\chi=1-dR/ds+C\,d\log N/d\chi$.
A conformal change of flat spacetime leaves those optical angles
unchanged and can still give a spatial turn. The script checks
this example, the sign, the band factors, radial relabelling,
both null profiles and the angular error bound using rational
test profiles. Run **python3 -IBS rings.py**. No native direction
transport, spherical markers or physical area response is
established by these controls.

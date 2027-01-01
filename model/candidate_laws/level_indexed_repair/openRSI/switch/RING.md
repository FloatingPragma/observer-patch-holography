# A gravity test with two incoming directions at each observer

**2b · OW-26 · conditional prediction.** Can observers check the [entropy response measured by 21 and 36](GRANT.md) without passing a gyroscope between them? In a weak static spherical reconstruction they can use the angle between light rays from two neighbours and a comparison of clock rates. On the four preparations at opening 1502 this gives **one negative integral followed by three zeros** if the proposed area link holds for the original shared records. The controls make a radial clock bias visible. The receivers, light and clock calibration for this test have yet to be established on these preparations.

## What each receiver compares

Use [the same survey](../../experiments/cut_variance/nested_sources/annular_balance/motion_and_light/CHORDS.md) and observer 0's pilot. Write the proposed static description as

$$
 ds^2=N^2(-c^2dT^2+d\chi^2+C^2d\Omega^2),\qquad N(0)=1.
$$

$T$ agrees with 0's clock at the regular centre. $\chi$ is half the corrected radial round-trip duration there times $c$. A prompt reflection or bounded latency is essential. Proper radial length obeys $d\sigma=N\,d\chi$ and the areal radius is $R=NC$. Neither a site label nor a repair count supplies a radius.

At equal radar range use stationary observers $W_1,\ldots,W_m$ in order on a great circle. At one event $W_j$ compares incoming directions from its two neighbours. Use the same reversible, direct, equatorial ray segments, with negligible motion or independently bounded aberration. Require a simple convex polygon enclosing the centre once, with each short edge inside the ring. Verify the correspondence and cyclic order with the central observer. A common rotation of both local directions cancels. Count the exterior turns with the positive traversal convention. If $I_j$ is the interior angle, set

$$\tau=\frac1{2\pi}\sum_j(\pi-I_j).$$

The rays are geodesics of the optical metric $d\chi^2+C^2d\phi^2$ and the conformal factor preserves local angles. By [Gauss–Bonnet in the optical metric](https://arxiv.org/pdf/0807.0854#page=3) the disk integral of $K=-C''/C$ divided by $2\pi$ is $1-C'(\chi)$. The polygon gives $1-\tau$. Here primes mean $d/d\chi$.

**Finite edges.** If every edge stays within radial depth $\Delta<\chi$, the region between the polygon and the circle lies in that strip. Hence

$$
 |\tau-C'(\chi)|\le\int_{\chi-\Delta}^\chi |C''(y)|\,dy .
$$

One can take $\Delta=L_{\max}/2$ since the nearer endpoint lies at most half an edge away. Obtain each optical length $L$ by a prompt reversible round trip timed locally, dividing $c$ times the duration by $2N$ at the sender. Alternatively, on this strip if $|C'/C|\le M$, use $\min(L_{\max}/2,ML_{\max}^2/8)$. Indeed the unit-speed geodesic equation gives $|\ddot\chi|=|(C'/C)(1-\dot\chi^2)|\le M$. The quadratic with this second derivative bound and equal endpoint values bounds the sag. Add the sum of the individual angle errors divided by $2\pi$. Bounds on curvature and calibration have to come from independent controls. The [chord and area comparison](../../experiments/cut_variance/nested_sources/annular_balance/shell_survey/radar_area/README.md) is another check of the marker assignment.

## Which part is missing from light?

The [spatial direction test](../../experiments/cut_variance/nested_sources/annular_balance/motion_and_light/RINGS.md) measures the signed fraction of a turn on the branch continuous from flat space. Exactly,

$$
 1-\frac{dR}{d\sigma}=1-C'-C\,\frac{d\log N}{d\chi}.
$$

For example, $C=\chi$ and $N=\exp(\lambda\chi^2/\ell^2)$ give flat optical polygons at every exposure and spatial return $-2\lambda\chi^2/\ell^2$. Optical angles alone miss the entire response.

Use an independently repeatable oscillator at each marker. Received pilot frequency divided by the central standard is $1/N$ for identical calibrated standards. Check phase labels and both transmission directions. Locking the receiving oscillator to the pilot removes the comparison. Even reciprocal ratios allow radial drift of the local standards. Bound it by bringing the standards together under controlled transport or by an independent clock theorem.

Freeze $\ell=c/\omega_0$ at the flat reference, set $z=\chi/\ell$, and let $\delta$ be the same small exposure variation on all records. Write $D=\delta(1-C')$ from the polygon limit, $n=\delta\log N$ and $h=\delta(1-dR/d\sigma)$. Since $C=\chi$ at the reference,

$$
 h=D-z\,\frac{dn}{dz},\qquad
 J_{ab}=\int_a^b z^2h\,dz
 =\int_a^b z^2(D+3n)\,dz-[z^3 n]_a^b.
$$

The last expression uses no numerical derivatives. A constant offset of all log rates cancels. With an independent spatial return, a second test predicts the relative rate $n(b)-n(a)=\int_a^b(D-h)\,dz/z$ without any entropy assumption. A nonconstant offset can change these tests. No comparison of distant orientations enters the optical measurement.

## What to hold out

Vary the probability of donor 3 at equal independent donor and bystander weights on the four archived releases. The [fixed-volume identity](../../experiments/cut_variance/nested_sources/annular_balance/motion_and_light/RINGS.md#from-a-turn-to-a-fixed-volume-variation) gives
$8\pi J_{ab}=b\beta_b-a\beta_a$ with $\beta=(-\delta A+2\delta V/r)/\ell^2$. Endpoint shifts drop out because the reference turn vanishes. There is no need to survey the unobserved core. Apply the additional premise $s_i=\eta_i\ell^2\beta_i$ with finite positive gains to the [measured slopes](GRANT.md). Let $x_i$ denote the reference radius at depth $i$. Reserve each band separately.

| Band in depth labels | Predicted $J$ on the original shared partition | After adding the bystander reports |
|---|---:|---:|
| 3 to 4 | $-x_3\log 2/(8\pi\eta_3\ell^2)$ | 0 |
| 4 to 5, 5 to 6, 6 to 7 | 0 on each | 0 on each |

A zero integral allows a changing sign inside the band. It gives a useful test without knowing a gain. Hold out the clock at the upper endpoint of a zero band. From the lower clock and interior comparisons the prediction is
$b^3 n(b)=a^3 n(a)+\int_a^b z^2(D+3n)\,dz$. Use interior quadrature independent of the held reading. On the first band the upper clock term must strictly exceed that right side for the original partition. A later decision to reveal the bystander cannot change an earlier sealed clock comparison.

For the [three-band weights](../../experiments/cut_variance/nested_sources/annular_balance/motion_and_light/CHORDS.md#the-comparison-four-markers-buy), the weaker combined test is $2\sum_i w_i J_i/\Delta_i=2D(f_L)-D(f_M)$ under the common weak geometry. Here $D(f)$ denotes the weighted motion or light statistic of that survey. The band tests retain information lost by that combination.

**Resolution.** For errors $\epsilon_D,\epsilon_n$ on the inferred variations, add
$(b^3-a^3)(\epsilon_D+3\epsilon_n)/3+(a^3+b^3)\epsilon_n$. For midpoint bins with exact weight $\int z^2dz$, include half the bin width times a Lipschitz bound in each interior error. For two exposures divide the sum of their measurement errors, including polygon errors, by their separation and include the derivative approximation error. For a centred difference of half-width $d$ this is at most $d^2\sup |f'''|/6$ for each smooth response $f$. Include marker, pilot and weak-field errors separately. If $|s_i-\eta_i\ell^2\beta_i|\le e_i$, add $(a e_a/\eta_a+b e_b/\eta_b)/(8\pi\ell^2)$. A strict sign needs a resolved margin.

[Replay](ring.py) checks the angular enclosure on a curved example and the linearized identities with exact polynomial integrals, including a clock offset and a conformal control. The geometric examples are supplied. Run `python3 -IBS ring.py` here.

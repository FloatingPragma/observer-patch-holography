# Locating the finite frequencies from park counts

[Plan](FRINGE_PLAN.md) · [Fringe experiment](fringes.py) ·
[Moment reader](spectrum.py) · [Spatial survey](spatial.py) ·
[Inference](inference.py) · [Tests](test_spectrum.py)

## How one receiver reads a phase

Use the full lines of the [band experiment](BAND.md). P is the
first spare on the branch that delivered the negative to site zero.
It is 1600534775 on World and 3328 on Level 4. With the negative
at zero the directed link from zero to P reads $f=-3$. With the
negative at P it reads $f+3$. Use a second supplied preparation
$f=-2$ at the same address. Keep the line links unchanged.

Visit that link once. Release the line for $n$ lists with the P
exchange closed. The electric price of the link continues to act.
Serve the last contact of the line alone for $jD$ further visits,
then visit the first link to P once more. Ask P if its charge
is negative. Use $j=0,1,2,3$ on fresh copies. The last contact
cannot feed either input of the recombiner. Use $D=19$ and 57
respectively. The relative phase increment is

$$
 \delta=D[f^2-(f+3)^2]/108=19/12 .
$$

Write $U$ for the list acting on the moving arm divided by the
parked phase. The complex return is $F_n=\langle0|U^n|0\rangle$.
Only the two inputs can reach P. Squaring their coherent sum gives

$$
 p_j(n)=B_n+\operatorname{Re}(C F_n e^{-ij\delta}).
$$

$C$ is independent of the stop. Calibrate at $n=0$, where $F_0=1$.
For the four probabilities $a,b,c,d$ recover
$x=\cos\delta=(d-c+b-a)/(2(c-b))$. Take positive sine on the
registered branch $0<\delta<\pi$. For every row recover

$$
 B_n=\frac{a+c-2xb}{2-2x},\qquad X=a-B_n,\qquad
 Y=(b-B_n-xX)/\sqrt{1-x^2}.
$$

Divide $X+iY$ by its value at zero. The fourth delay tests
$d-c+b-a=2x(c-b)$ at the other stops. Copying the park bit after
the splitter removes the cross term. Its control at one list
includes zero contrast on both lines for both prices.

## How many frequencies can P separate?

The held arm and the finite one-mark sector imply positive moments
$F_n=\sum_s w_s z_s^n$ of at most $N$ unit phasors, for $N$ homes.
Here $w_s$ is the squared projection of site zero. The inference
needs that rank limit and coherent repeated release. It uses no
eigenvectors of the simulated line. Set $F_{-n}=\overline{F_n}$.
Use stops 0 through $M+255$, with $M=64$ and 1024 respectively.
For $0\le a,b<M$ form

$$
 (H_j)_{ab}=F_{b-a+j}/M,\quad j=0,1,8,64,256,\qquad G=H_0 .
$$

Compress every matrix in the same measured top $N$ subspace of
$G$. If each complex moment has error at most $e$, the Frobenius
error before projection is at most $e$. Check the basis defect
against $10^{-10}$. Allow $\epsilon=e(1+10^{-10})+10^{-10}$
for compression and numerical error. Hats denote the measured
compressed matrices. For an approximate diagonalization $V D V^*$
of $\widehat G$ a lower bound is

$$
 L=\min(D)(1-\|V^*V-I\|)-\|VDV^*-\widehat G\|-\epsilon .
$$

The measured diagonal is positive and $L>0$. Thus the rank
limit is attained. The exact compressed matrices have the form
$G=C^*C$, $H_j=C^*\operatorname{diag}(z_s^j) C$ with $C$ square
and invertible. This follows by factoring the moments with rows
$\sqrt{w_s}(1,z_s,\ldots,z_s^{M-1})$ before compression.

Use a unit generalized eigenvector $v$ of the measured first shift
and Gram matrix and project its eigenvalue to the unit circle at $z$.
For **one and the same** exact atom the combined chord error satisfies

$$
 \left(\sum_j |z_s^j-z^j|^2\right)^{1/2}
 \le R=
 \frac{\left(\sum_j(\|(\widehat H_j-z^j\widehat G)v\|
                         +2\epsilon)^2\right)^{1/2}}
 {\sqrt{L(v^*\widehat Gv-\epsilon)}}.
$$

Indeed $C^*$ has smallest singular value at least $\sqrt L$.
After squaring and summing, the right side squared bounds the
average squared error with weights $|(Cv)_s|^2/\|Cv\|^2$.
At least one atom does as well. Put $\beta=2\arcsin(R/2)$.
Starting at shift one, pass from shift $i$ to $j$ only if
$\beta(1+j/i)<2\pi$. The previous arc then excludes every
alias except the central one. The final radius is $\beta/256$.
Require all arcs disjoint including across the angular cut. This
accounts for every frequency. A missed or dark line, poor
conditioning or aliasing can fail this measurement.

To compare with the [early return prediction](BAND.md), add
$2g+[f^2-(f+3)^2+3/2]\Theta$ to each angle and wrap it. The
first term removes the exchange phase, the rest removes the
park price difference and the electric midpoint. The neutral
return fixes $g$ and H,Y give $\Theta$. Changing the park price
moves the raw angles by $6\Theta$. The recentered intervals
overlap for each of the 12 and 80 frequencies. Exactly one
frequency on each line lies strictly inside the periodic gap.

## Where does each frequency appear?

On the 80-home preparation with $f=-3$, select the line inside
the gap and the first five positive lines **after** the park
survey. The [six filter tunings](spatial.py) are fixed for the
next experiment. Use new copies and even sites $j=6,8,\ldots,74$.

After splitting, guide the mobile part to $j$. For each crossing
use two visits and ask for absence of the negative at the old end.
This preserves the parked alternative. On return from the free
release, first require absence everywhere except P and $j$,
then reverse the guide with the same questions. Recombine as
above. Any failed guide or failed return contributes no hit.
The complex fringe now has a fixed site-dependent gain times
$\langle j|U^n|j\rangle$. Divide by the fringe at zero from
the same guide. This removes phases and losses in both directions
without conditioning the count on a successful return.

Choose $n$ as the absolute difference of two sums of four independent
uniform integers in $[0,511]$. At tuning $\tau$ make two banks
of binary reports with values $\pm1$. On a P hit the means are
$\cos(\tau n)$ and $\sin(\tau n)$ respectively. On every miss
the mean is zero. Apply the same linear fringe recovery to each
mean. Take the real part from the cosine bank and add the imaginary
part from the sine bank. This averages the cosine of the difference
frequency. The cosine is even, so the absolute value in the stop
law has no effect. Multiplying the eight characteristic functions
gives

$$
 \sum_s w_s(j)
 \left[\frac{\sin(512\Delta_s/2)}{512\sin(\Delta_s/2)}\right]^8,
 \qquad \Delta_s=\arg z_s-\tau .
$$

Check the target distance below 0.0002 rad and all other circular
distances above $d>0.04$ using the moment intervals. The weights
sum to one. Allow leakage $(512\sin(d/2))^{-8}+10^{-13}$ for
other lines. The remaining positive multiplier is the same at
every site. On the central line the readings at sites 6, 40 and
74 are 0.00004589, 0.00160112 and 0.05586411 respectively, each
within 0.00000014. The increase towards the far end is resolved.

## From intensities to a spatial scale

In the two-layer representation of the [interior](BAND.md), at
fixed frequency the determinant equation is linear in
$e^{ik}+e^{-ik}$. In the interior this is a scalar second-order
difference equation in cell number. Equivalently, multiply the
two-component equation by its adjugate with cell shifts in place
of $e^{ik}$. Both steps fit within the selected sites' margins.
For distinct oscillatory roots $k=\pi\pm2q$ the even-site
amplitude is a sum of the two waves. Its intensity has the form
$A+B\cos(2qj)+C\sin(2qj)$. The order argument preserves these
intensities. For an evanescent pair replace the oscillations by
two exponentials with exponents $\pm2\kappa j$.

For four equally spaced intensities $a,b,c,d$ at separation $s$,
take $(d-c+b-a)/(2(c-b))$ whenever the denominator is resolved.
First differences satisfy the two-root recurrence, so the result
is $\cos(2qs)$ or $\cosh(2\kappa s)$. Intersect over positions and
even separations 2 through 16. The oscillatory survey measures
a folded wave number. Use the near branch $0<q<\pi/4$. The even
sites alone tie it with $\pi/2-q$. The latter gives
$\cos\omega\le r^2$ in the tested interior and all five measured
cosines exceed that bound. The fit below uses the near branch
without imposing any quantization from the length of the line.

| Mode | Angle per list | Wave number per home |
|---|---:|---:|
| 1 | 0.0926106 ± 0.000016 | 0.0392702 ± 0.0000005 |
| 2 | 0.1335122 ± 0.000014 | 0.0785402 ± 0.0000005 |
| 3 | 0.1822315 ± 0.000014 | 0.1178102 ± 0.0000007 |
| 4 | 0.2338317 ± 0.000013 | 0.1570801 ± 0.0000006 |
| 5 | 0.2866442 ± 0.000013 | 0.1963501 ± 0.0000006 |

Use rows 1 and 5 to determine the line through
$(4\sin^2 q,4\sin^2(\omega/2))$. Its slope is
$0.4999665\pm0.000072$. All three intervening rows agree within
0.000017 in the ordinate. Converting the intercept
$4\sin^2(\mu/2)$ gives $\mu=0.0740986\pm0.000024$.
For the central frequency $\omega_e=-0.0050754\pm0.000115$
the measured decay is $\kappa=0.0522385\pm0.0000012$. With the
same fitted slope $S$ the evanescent continuation predicts

$$
 4\sin^2(\mu/2)=4\sin^2(\omega_e/2)+4S\sinh^2\kappa .
$$

This gives $0.0740986\pm0.000015$. The two estimates share the
slope and phase origin. The [early returns](BAND.md) give an
additional comparison on separate copies.

For comparison use $q^2,\omega^2$ as the axes. All three
intermediate residuals exclude zero. Even allowing a free common
frequency origin $c$, a line through $q_i^2,(\omega_i+c)^2$
has to interpolate each triple. Subtract the interpolated squared
value at its middle point. The $c^2$ terms cancel, leaving a
linear equation. Modes 1, 2 and 5 require
$c=-0.0015092\pm0.000245$ and modes 2, 4 and 5 require
$c=-0.0033723\pm0.000652$. These intervals are disjoint.
This excludes a single exact continuum dispersion for these five
readings on this branch with a common clock, ruler and frequency
origin. The small-wave-number expansion remains available.

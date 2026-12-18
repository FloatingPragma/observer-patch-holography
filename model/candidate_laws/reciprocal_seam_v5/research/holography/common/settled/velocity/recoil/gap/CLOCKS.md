# Can the clocks tell when to look for the negative?

**Yes, on these seven releases.** On fresh copies the two clocks
recover 98 out of 98 hidden pairs of dates. Their readings
predict the return and the arrival in the far half of the line
from two different launches. All 392 probability intervals agree,
including 112 at four new stops. The calculation uses no motion
readings to calibrate the clocks or fit the dispersion.

[Plan](CLOCK_PLAN.md) · [Experiment](two_clocks.py) ·
[Counts](clocks.json) · [Reader](date.py) · [Checks](test_date.py)

## What is timed?

Use the [registered openings and pins](PLAN.md) and the [charge
clock beside the line](BAND.md). One observer C asks if its
triplet has colour 2. Y asks if it carries the positive charge.
Use the same preparation for each question on separate copies.
At H attach C, then D and E. Keep both attachments to H internal
with exchange off. Start C,D,E at 2,1,1 with zero connecting
fields. Their equal loads leave the primary unchanged. All three
charges are one, so exchanging colours changes no electric reading.

| Replica | H | Y | C | D | E |
|---|---:|---:|---:|---:|---:|
| World | 1600534769 | 1600534746 | 1600534771 | 1600534768 | 1600534724 |
| Level 4 | 3586 | 3598 | 2561 | 2572 | 2566 |

After the first HY pulse release the line and CD, DE in the
sealed order. The latter two contacts occupy the first two
matchings, CD first on World and DE first on Level 4. Every list
already has room for both. The electric hand continues through
every matching. The colour hand advances only at its own contacts.
After the unknown window give C zero through six more complete
colour lists for the seven separate terminal questions. On the
Y copies serve the far contact of the line for 0, 170, 340 or 510
additional comparisons before the last HY pulse. The extra visits
are part of the analyser. The separate motion copies stop at the
end of the original window.

The generator on this preparation is a sum on three factors.
In particular, the zero price of CD, DE and HC persists through
every comparison. The [full orbit check](test_date.py) enumerates
all 48 joint inputs on the eight-home line with the five clock
homes, including all link fields. It compares a full list and
the pulse against separate factors. These disjoint readers give
independent instruments under the same controller. Which contacts
run together is supplied.

## The smallest hand tested that distinguishes every service

Take $l$ full services of CD. On the colour subspace one visit
multiplies the active pair by the two-site matrix with diagonal
$(1-i)/2$ and off-diagonal $(1+i)/2$. The uniform vector is
fixed. The product of the two visits has determinant $-1$ and
trace $1-3i/2$ in either order. The other eigenvalues are
$z=(\sqrt7-3i)/4$ and $-\bar z$. The uniform weight at C is
$1/3$. Its first return amplitude is $(1-i)/2$, which fixes
the other two weights. Therefore the exact return probability is

$$
 p_l=\left|\tfrac13+B z^l+D(-\bar z)^l\right|^2,\quad
 B=(1+1/\sqrt7)/3,\qquad D=(1-1/\sqrt7)/3 .
$$

Even one **exact probability** determines a sharp integer date.
Write $z=-i e^{i\beta}$ with $\cos\beta=3/4$. Set
$A_l=2^{l+1}\cos(l\beta)$ and $S_l=2^{l+1}\sin(l\beta)/\sqrt7$.
Both obey $x_{l+2}=3x_{l+1}-4x_l$ with initial pairs $(2,3)$
and $(0,1)$, so both are odd integers for $l\ge1$. Then

$$
 p_l=\frac{|2^l+(-i)^l(A_l+iS_l)|^2}{9\cdot 2^{2l}} .
$$

The numerator is two modulo four. The gate entries have dyadic
real and imaginary parts, so the odd denominator cancels.
The reduced denominator is exactly $2^{2l-1}$, with $p_0=1$
separate. This is an identifiability result. Inferring such a
denominator from a finite count would be ill-conditioned.
For replay the generator checks the dyadic grid through service
16 before mixing dates. It rounds sampling ties upward. The
sixth return is exactly $797/2048$, halfway between two bins. A
two-home hand repeats after four visits and the tested four-home
hand repeats after twelve.

## Reading two dates, including mixed stops

Use seven consecutive colour probabilities. Let $T$ shift by one
service. The frequencies of $p_l$ are
$\mathcal Z=\{1,z,\bar z,-z,-\bar z,-z^2,-\bar z^2\}$.
Their distinctness follows since $z$ is not a root of unity.
Indeed $-z^2$ has real part $1/8$ and twice that real part
would have to be an algebraic integer for a root of unity.
Apply the polynomial

$$
 \frac{3}{B}\prod_{\lambda\in\mathcal Z\setminus\{z\}}
             \frac{T-\lambda}{z-\lambda}
$$

to recover $z^l$. The coefficient retained is $B/3$ before
normalization. A shared random stopping procedure gives
$\mathbb E[z^l]$ by linearity.

For Y take the four readings $a,b,c,d$ at a stop of $k$ matched
comparisons. The [electric interference](BAND.md) has the form
$P_j=A+R\cos(\phi+k\delta+j\Delta)$ with $\Delta=170\delta$.
The opening at zero gives
$x=\cos\Delta=(d-c+b-a)/(2(c-b))$. Take $0<\Delta<\pi$ on
the registered calibration branch. At all stops test this
relation and form

$$
 Z=(a-c)+i[x(a-c)-(b-d)]/\sqrt{1-x^2}.
$$

The differences have common amplitude $2R\sin\Delta$ and phases
separated by $\Delta$. Dividing $Z$ by the sharp opening value
therefore gives $e^{ik\delta}$ or its expectation. The charge
rate is measured as $0.00925925926\pm0.00000000012$ radians
per comparison. At the registered $\delta=1/108$, its powers
also never repeat since $\pi$ is irrational.

If both exact expectations equal the phasors of a sharp pair,
the stop has that pair with probability one, even for an
unbounded distribution of integer dates. For a unit phasor $V$
and unit target $v$, the mean squared distance is
$2(1-\operatorname{Re}(\bar v\mathbb E V))$. Zero distance
forces equality almost surely. Apply this to each marginal.
The proof requires the same stop law across analyser choices,
fixed hardware and the stated release sector.

## What survives finite sampling?

Use the [grouped sampling convention](README.md#precision-and-replay)
with $2^{60}$ trials per question and $7\times10^{-11}$ added
to the sampling radius for rounding and numerical evaluation.
There are fewer than 1,800 proportions in this additional survey.
Their combined Hoeffding tail bound is below $1.6\times10^{-14}$.
The copies and sampler are simulated. The delay calibration and
the opening are shared within a route.

Mask the two integer dates and present the rows in shuffled order.
Search for a unique interval overlap separately on the grids
$0\le l\le128$ and $0\le k\le896$. Check the separation of each
power from one, which bounds all pairwise separations by taking
differences of exponents. The bounds are 0.037 and 0.0038 in
chord units, including the measured charge rate uncertainty.
For a matched interval take its midpoint normalized to unit
length $v$ and a radius $r$ from that point. On a grid with
separation $s$ any other date has distance at least $s-r$.
Thus the fraction of different dates is at most

$$
 \frac{2(1-\operatorname{Re}(\bar v\mathbb E V))}{(s-r)^2}.
$$

With the two marginal bounds added, every reported pair has
less than 0.008 weight available for other dates in the search
window. Each equal mixture of the first two shuffled stops fails
on both hands. Outside the window, almost repeated phases can
defeat any fixed nonzero resolution.

## Timing the negative

| Route | Matched comparisons per colour service | Masked pairs recovered |
|---|---:|---:|
| World 8 | 3 | 14/14 |
| World 12 | 4 | 14/14 |
| Level 4 at 12 and 40 | 4 | 28/28 |
| Level 4 at 48 and 72 | 5 | 28/28 |
| Level 4 at 80 | 7 | 14/14 |

For each row infer $b=k/l$ from the clocks alone. With the
colour opening $g=\arccos\sqrt{p_1}$ on $(0,\pi/2)$ and the
link readings giving $u=3\delta/2$, apply the [band
reduction](BAND.md) in the sealed order. Use the actual number
of line homes and the two sharp launch sites. The clock
harmonic filter assumes the registered exchange angle. The
opening provides a separate measurement of that angle in the
prediction. All observed opening intervals contain $\pi/4$.
The order and rate have to allow all visits.

For the sharp-stop forecast, subtract the common exchange
energy $g$ on each matching. The remaining exchange coefficient
matrix has norm one in the single-mark sector, acting by a
negative swap on active blocks and by minus one elsewhere.
The centred electric coefficient also has norm one. The
Duhamel bound on a gate error is the sum of the two angle
errors. Multiply by $k$ for the whole window and add the
numerical propagation allowance of the band reader. All
probability radii are below 0.00001. These are forecasts for
the sharp copies actually generated. A forecast robust to
arbitrary mixtures in the window must also allow the possible
off-date weight above.

The two clocks read different aspects of the same procedure.
Extending the World line from 8 to 12 changes their tick ratio.
The common rate on the two twelve-home releases is a
successful transfer. A constant conversion on all seven routes
is excluded. Neither clock is established as a proper clock of
the reconstructed geometry. The records do not supply a
frequency origin for the mass of a free particle.

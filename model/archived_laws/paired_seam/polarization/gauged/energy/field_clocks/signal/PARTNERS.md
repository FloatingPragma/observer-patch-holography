# Can the other spin tell how charge travels?

**2a · Observer measurements.** On Level 1, homes 16 and
17 calibrate neutral probes. At the stronger interaction
they choose 89604 ticks of 16 for a charged comparison.
They compare the [first spin](SPECTRUM.md) with a second
experiment that lets its partner turn too. The electric
rule gives a positive score above 0.93. Giving the same
matter labels global charge and leaving the links uncoupled
gives a negative score below −0.93. These calculated bounds
use the central booking. The sign survives the stated
uncertainty in the choice of booking.

Both experiments use the same two-contact path A to B.
Each comparison uses the same tick of A at both endpoints.
The [reader](partners.py) chooses a delay and an axis
before seeing the four charged signs. It receives no
branch name. On Levels 1 through 4 at two couplings, two
tick choices and both charge rules, the 32 calculated
decisions agree with the corresponding emission.

## What the partner feels

In the second comparison leave both spins free in the
reference arm. The charged arm keeps the vacancy and double
occupation in the first spin. Each second spin remains
singly occupied and free. Rephase its flipped basis vector
to make the transverse element positive. Launch every
free spin at the same tilt as in the first experiment.

At either endpoint use the [neutral calibration](HANDS.md)
with circulation three in place of one. Write
$R=\sqrt{C_Z/C}$, $A_0=(B-C)/2$, $d=D-B+C/2$. Let $N$ be
the projector onto the flipped basis vector. Define

$$
 k=\begin{pmatrix}-1&R\\R&1\end{pmatrix},\qquad
 h=A_0(k+I)+dN .
$$

Write $J(h)=h\otimes I+I\otimes h$. Relative to the
ordinary diagonal of each arm the three local matrices
in ticks are

$$
 H_1=h+(C/4)(k+I),\quad
 H_2=J(h)-(C/4)(k\otimes k-I),\quad
 H_p=h-e(k+I).
$$

$H_1$ is the first reference with one free spin. $H_2$
is the reference with both free. $H_p$ is the partner in
the charged arm. Both first spins are fixed in the latter
arm, with zero trace of the mixing matrix in either the
empty or doubly occupied slot.

To see the coefficients, remove both spins from the
weighted star. The remaining mixing gives
$A_0=tM(a-2\lambda M)$. Each spin exchanges with the
ordinary neighbours at price $d=2t\lambda W/3$ when flipped.
The two spins have opposite on-site diagonals and equal
squared incident transport. With the chosen rephasing the
mutual normal ordered term gives $-t\lambda M^2 k\otimes k$.
Fixing the partner in its ordinary word gives $H_1$.
In the electric arm the endpoint sees half the first link
price and a third of the middle home's price. Thus
$e=t\lambda M(5/6)f(3)$. The decrease of a neutral reversal
on a loop through this same home is $4e$. The global
hypothesis uses $e=0$ despite the same neutral calibration.
These predictions assume the two declared charge assignments.

## Cancel the large phase

Let $l$ denote the lowest eigenvalue. The leading line
moves by $l(H_p)-l(H_2)+l(H_1)$ per endpoint. Sum over
the two endpoints to get $\Delta_E,\Delta_G$ for the
electric and global alternatives. At a delay $n$, form
the complex signs $Z_1,Z_2$ as for the first transfer.
The product $Z_2\overline{Z_1}$ cancels the entire
diagonal transfer phase. It includes a phase from the
free partner on the loaded path. A common phase added
to both experiments is invisible.

Book the nearest integer to $\pi/(\Delta_E-\Delta_G)$
using the centres. Read the real part of this product
after rotation by $-n\Delta_E$. The leading contributions
lie near opposite ends of the real axis. The detector
calculation includes **every** frequency of the two arms.
A score interval containing zero leaves the alternatives
tied. The decision tests just this pair of rules. A
different coupling with the same two responses remains
compatible.

## Resolution of the decision

* Use the calibrated phase intervals through $2^{30}$
  ticks. Each endpoint contributes six settings. The 744
  means need 63018 independent copies each at joint risk
  0.005. For the four charged signs the corresponding
  count is 36889 at risk 0.005. The sign error is 0.02.
* For the radius of a lowest eigenvalue use the operator
  norm of the matrix error. With $U=\sqrt{1+R_{\rm high}^2}$
  the error for $h$ is at most
  $r_{A_0}(U+1)+|A_{0,c}|r_R+r_d$ for radii $r$ and centre
  $c$. The tensor square incurs at most $2Ur_R$. The
  code adds the three bounds and a numerical allowance.
* Let $D_-$ and $D_+$ bound the positive difference of
  the two forecasts. Every compatible booking is at most
  $n_*=\lceil\pi/D_-+1/2\rceil$. For the larger forecast
  radius $r$, allow $2n_* r+D_+/2$ for the phase error.
  This covers any two central values inside the envelopes
  and rounding to a tick. The report gives signs at the
  central booking and the error bound for all bookings.
* Add twice the weight outside the leading line in each
  experiment. The weights come from the declared launch
  and are independent of delay. Extend the detector bound
  to $2^{90}$ checks at delays through $2^{21}$ ticks.
  Keep failures at zero. Add twice the amplitude error
  and twice $10^{-5}$ for working precision to the sign
  error. For that total $w$, the complex product incurs
  at most $2\sqrt2 w+2w^2$. The full bound stays below
  0.86 from the ideal signed unit score. The counts
  describe a demanding supplied apparatus.
* The [tests](test_spectrum.py) check both released
  matrices against rotated determinants of the original
  occupied orbitals. They also erase a contrast, vary a
  common phase and check equality of the neutral bookings
  between the two laws.

# Can a neutral clock forecast the work of a charged transfer?

Five neutral readings at A predict the sum of removal and
addition in the charged weak component at the same home.
A separate comparison of five transfers preserves integer
charge and tests that sum. Another instrument with a cyclic
charge reference tests removal and addition separately.

On Level 1, A is home 16. Use a fresh copy of the settled
preparation without the external circulation. The [report](__main__.py)
gives the following central values at the stronger coupling,
in radians per tick of A.

| Reading | Neutral forecast | Charged comparison |
| --- | ---: | ---: |
| Removal | 0.462305 | 0.462303 to 0.462307 |
| Addition | 0.478407 | 0.478405 to 0.478409 |
| Sum | 0.940712 | 0.940710 to 0.940713 |

The sum per neutral clock radian changes from 0.983751 on
Level 1 to 0.984722 on Level 4. Both charge assignments give
the same material cost at fixed mixing. These measurements
alone cannot identify the charge. The spin slots, equal weak
mixing, energy reference and on-site spin axes are inputs.

## Five neutral readings

Use the [three settled readings](README.md) for neutral
slot 8 at A to obtain the ordinary reversal $D$, decrease
$C$ with its spin mate reversed and decrease $N$ with all
neighbouring mates and partners reversed. Write
$B=D+3C/2-N/2$. Add two readings in the transverse $Z$
basis. The spin diagonals of the on-site Wilson term are
$u,-u$. Orient each pair from its lower to its higher value.
Reverse the first spin with the second at its lower and
then higher setting. The decrease $C_Z=4t_A\lambda u^2$
follows because every incident exchange with an ordinary
neighbour has the same squared overlap for either $Z$
choice. The two spins have no on-site off-diagonal link.

At zero flux let $M$ be the common mixing magnitude of
these weak slots and $a=1+2\lambda S$. In the [occupied
word energy](../settling/neutral.py) removal loses the
ordinary diagonal $-M$. The change of occupied square is
$-M^2$. Addition changes the occupied square by $M^2+2u^2$
and adds the incident exchange $2\lambda W/3$. Thus the
two material costs in ticks are

$$
 r=t_A(Ma-\lambda M^2),\qquad
 p=t_A(Ma+\lambda u^2+2\lambda W/3).
$$

Since $C=4t_A\lambda M^2$ the [neutral reader](weigh.py)
predicts $r=B/2-C/4$ and $r+p=D+(C+C_Z)/4$. Use the
[phase protocol](DETECTION.md) and a separate risk 0.01
for the five settings. The charged reader uses the same
A tick within its comparison and its own sampling budget.
A term proportional to signed integer charge can shift
the two costs oppositely while preserving their sum.
The [cyclic reference](../settling/individual/README.md)
can distinguish that change only with its stated controller.

## Why the field subtraction changes

Use the [three-home procedure](../settling/individual/triangle.py).
In each transfer the price on the two-contact path has
profile $f(1/2,1,1/2)$. The quadratic form of the matched
$K$ on this profile is $-f^2/3$. Each separate chordless
loop has zero quadratic form. Its cross term with the path
at one endpoint is $f^2/3$ before multiplying by $-\lambda$.
The self and two internal neighbour contributions at the
endpoint cancel. The path's middle home supplies the
remaining neighbour share. The opposite endpoint misses
the loop and its star.

Consequently applying the original subtraction adds a bias
$t_A\lambda f^2/2$ to each material comparison. To measure it,
book two empty disjoint faces with one joining contact. Add
the same circulation on the first with and without the second
loaded. The difference $J=-t_A\lambda f^2/3$ comes from the
single joining edge. Add $3J/2$ to the original estimate.
This uses two more phase settings per direction. The test
reserves the sixth directed transfer. It also checks all ten
spin slots. In the 210-coefficient comparison the two arms
have identical electric words, so the entire extra term
cancels. Its [short exposure bound](DETECTION.md) also fits
the original $800n$ limit.

## Does changing the field rule stop the vacancy?

Repeat the [five-home release](../settling/movement/ring/README.md)
with the field correction on all 2730 words. On Level 4 with
the stronger interaction the forecast gives a probability
above 0.326 from every start for a matching vacancy two
contacts away. The single route from A gives an upper bound
below 0.020. The [projection](../settling/movement/ring/PROJECTION.md)
uses all five internal link prices and both orders of the
price and face shift.

The [checks](test_scale.py) rotate occupied spinors in the
original Wilson operator, build the added operator from every
home's link records, and omit the extra calibration to expose
the bias. A passing work test and motion in a monitored
pentagon leave the free three-dimensional dispersion and
species of the carrier open.

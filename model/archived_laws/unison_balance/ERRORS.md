# Can an unresolved pulse force an answer?

Unison Balance. The final law remains open. The
[instruments](instruments.py) return no estimate unless the
measured rows determine one within the chosen radius. The
bounds below concern the ideal arithmetic of the [law](LAW.md)
and the finite reader. Agreement on two numerical replays
tests rounding on the host. It gives no interval guarantee
for the floating point background evolution.

## 1 · Substrate

The extra comparators round to the nearest multiple of
\(2^{-21}\). Take \(r=0.50001\,2^{-21}\) for each error.
The path, signed codes and occupancies are exact. Both
holders store reversed contact words. Each comparison
requires an active contact with the stated incoming counts.
The replay keeps all the holds and the final incomplete
segments. The time or frequency of the comparison is
outside the inference.

## 2a · Observer measurements and effective quantum fields

Write T for the matrix of the three unit analyser axes
and L for the operator norm of its inverse. Each power
projection has the form \((e+n\cdot p)/2\). The error
radii for a single four-vector, a pilot rotation and the
aperture contrast vector are
\[
  u=r\sqrt{1+27L^2},\qquad f=6rL^2,\qquad
  a=2\sqrt3 rL .
\]
Indeed each projected component combines two copies of
one meter and one of the total. The unit reference has
known total. For pilot rotation O the nine contrasts are
\(TOT^T\). The entry errors are at most \(2r\) and their
Frobenius norm is at most \(6r\). The fourth settings
check each inversion. The two measured contrasts on one
link must sum to zero after transport, within \(2a\)
plus f times the length of the measured far contrast.

To bring an increment into the starting frame, rotate
through j measured links. The product error is at most
\((1+f)^j-1\). Multiply it by the length of the measured
spatial part and add both single errors. True rotations
preserve the latter. In the forward check of a predicted
release add \(2u\) per exchange and f times the length
of the estimated vector before each rotation.

### Two inversions

Hats on the input quantities are implicit here. Suppose
s has error h and increment d has error w. The equation
from the pulse changes has row error \(2w\). Its right
side error is at most
\[
 2(h\|d\|+w(\|s\|+\|d\|))+2hw+w^2.
\]
For the port equation let m be the measured row. Its
error is at most \(b=2r+(1+f)^j(1+a)-1\), including
transport of the measured axis. The right side error is
at most \(b(\|s\|+h)+\|m\|h\).

For measured system \(Ax=y\) combine the row and
right side errors in quadrature to get bounds g and k.
An estimate x has radius
\[
 R={\|Ax-y\|+k+g\|x\|\over\sigma_{\min}(A)-g}.
\]
This follows by moving the term g times the unknown
solution error to the left. With a nonpositive denominator
or \(R>0.02\) leave the prefix unresolved. Retain the
first resolved prefix and propagate its errors from there.
The quadratic form has error at most \(R(2\|x\|+R)\).
Only after both estimates are frozen, test which opening
values are compatible. Missing and multiple matches are
allowed outcomes.

### Predicting the next impulse

The [recoil check](recoil.py) tests a conditional prediction.
The incoming pulse has intensity F and three components v.
The outgoing analyser supplies a direction n. Let g be
the outgoing intensity. Expanding conservation of the
quadratic form before and after the exchange, using
\(\|v\|=F\) and \(\|n\|=1\), gives
\[
  g\big(e+F-(p+v)\cdot n\big)=eF-p\cdot v .
\]
The estimator receives the incoming pulse and a direction
rounded to thousandths. Four outgoing projections supply
three differences that remove their common offset. They
are inverted, then normalized and rounded. No intensity
or error bar derived from g is passed through. The
prediction uses the direction of the same scattered wave.
It does not predict which direction occurs.

Let D have rows consisting of each of the first three
analyser axes minus the fourth. The three-vector error
before normalization is at most
\(c=4\sqrt3 r\|D^{-1}\|\). The error in g times the
unit direction is at most \(2c\) by the triangle inequality.
A direction rounded to thousandths adds
\(g\eta\), with \(\eta=\sqrt3/2000\). Leave zero
differences unresolved. Put \(H=(e,p)\), \(V=(F,v)\),
\(s=\|p+v\|+R+u\) and let n denote the reported direction
in the following bounds. Substitution of the measurements
into the equation gives absolute residual at most
\(A+Bg\) with
\[
 A=R\|V\|+(\|H\|+R)u+2cs,\qquad
 B=(1+\|n\|)(R+u)+\eta s.
\]
If the measured coefficient d of g exceeds B, dividing
and rearranging bounds the error of the predicted
\(\hat g\) by \((A+B|\hat g|)/(d-B)\). Otherwise give
no bound. This is a prediction of power. The meter
does not measure a frequency.

## 2b · Emergent consensus universe

For each resolved segment use the [measurement rule](measure.py)
before the next pair of offers is read. In the first
comparison the direction is zero. At later contacts the
link is available before the fresh noise. Other contacts
earlier in the same visit can affect the incoming pair.
Their noise is independent of the current pair of offers.
The measured port power, outgoing pulse and both phase
comparisons are withheld from the pulse forecast.

Put \(m=2\hat q-1\) for the predicted contrast. An
unphysical or unresolved estimate uses zero. Compare to
a different mean b. The log ratio for the signed offer z
is \((m-b)(z-(m+b)/2)\). The movement sign s alone gives
\(\log(\Phi(sm)/\Phi(sb))\). Against fair movement each
conditional likelihood ratio has mean one under the
respective ideal fair instrument. The product over
decisions is a nonnegative test martingale. The test
includes every opportunity after qualification and no
exposure count from the future. This argument also applies
at the random stop. Pairing controls on the same bookings
gives no further independent factors. The two scores for
the same offer are reported separately.

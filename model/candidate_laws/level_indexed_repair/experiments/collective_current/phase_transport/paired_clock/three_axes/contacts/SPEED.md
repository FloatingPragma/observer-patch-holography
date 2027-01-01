# How fast can a closed clock give six different answers?

For \(2\le n\le6\), take n pairwise distinct certain answers in order,
at arbitrary dates spanning \(\tau\). If E is the mean energy
above the lower bound of the Hamiltonian, then

$$
 \frac{E\tau}{h}\ \ge\ \frac{(n-1)^2}{2n}.
$$

Equality requires equal gaps and is attainable. For three
answers at **unequal** gaps the left side is strictly above
one. The result uses neither a dimension bound nor a return
of the state. It applies to the [operation comparison](README.md)
only under the predictor hypotheses below.

## From dates to moments

Use one time-independent Hamiltonian H bounded below by
\(E_0\), the same initial preparation on fresh copies and a
fixed measurement queried once. No external input, time
label, reset or feedback is allowed. Take E finite since
otherwise the bound is immediate.

Different certain answers have orthogonal supports. Undo the
common evolution and take the expectation in the preparation.
For any two of the n dates the characteristic function of
the energy above \(E_0\) vanishes at their separation, in
cycles with Planck constant h. More explicitly, choose a unit
of time D and write \(x=(H-E_0)D/h\) in the spectral measure
of the preparation. For every separation s in these units,

$$
 \mathbb E\exp(2\pi i s x)=0.
$$

This also holds for a mixed preparation. Equal gaps give the
[uniform moment bound](../../return_phase/ENERGY.md) with
period \(n\tau/(n-1)\). A uniform superposition on n
consecutive levels starting at the lower bound, spaced by h
divided by that period, attains it. This includes the case
of two dates. For background see [Margolus on counts of
distinguishable states](https://arxiv.org/abs/2111.00297).

## Three dates with unequal gaps

Set \(D=\tau\). The two gaps are \(1/2\pm d\) with \(d>0\).
If \(d>1/4\), the two-date bound on the shorter gap suffices.
Otherwise put \(v(t)=(\cos t,\sin t)\) and \(u=2\pi d x\).
The three vectors

$$
 v(\pi x)\cos u,\qquad v(2\pi x),\qquad
 v(\pi x)x\,\mathrm{sinc}(u)
$$

have zero expectation. The first is a half sum. The second
uses the entire span. The third is a rotated difference
divided by \(4\pi d\), with \(\mathrm{sinc}(u)=\sin(u)/u\)
continued by one at zero. At equal gaps the third argument
fails. Only the numerical inequality extends to that endpoint.

For each of five intervals of d the [checker](speed.py) gives
three coefficient vectors A, B and C in thousandths. Add
their dot products with the three vectors in order to x.
The result is strictly greater than one throughout. Taking
expectations proves the claim.

Here and below the linear interpolation error in one variable
is bounded by the supremum of its absolute second derivative
times the squared mesh divided by eight. Apply the estimate
in successive coordinates and add the errors, since linear
interpolation on each interval is a convex combination.
All numerical inequalities use Arb intervals.

* On \(0\le x\le8\) use steps 1/64 in x and 1/512 in d.
  With \(a,b,c\) the lengths of A, B and C, the second
  derivative bounds are
  \((3\pi/2)^2(a+8c)+3\pi c+(2\pi)^2 b\) in x and
  \((16\pi)^2(a+8c/3)\) in d. For the last term average
  \(xv((\pi+2\pi d t)x)\) over \(-1\le t\le1\).
* For \(x\ge8\) allow u to vary independently. Subtract
  \(b+\|A\cos u+xC\,\mathrm{sinc}(u)\|\) from x as a lower
  bound. At each fixed u the norm grows at most c per unit,
  with \(c<1\). Test x = 8. For \(0\le u\le4\) the norm
  is Lipschitz with constant \(a+4c\) by the same integral,
  so subtract another \((a+4c)/32\) at mesh 1/16.
  Beyond four use \(a<1.5,\ b<1/4,\ c<1\) and
  \(|\mathrm{sinc}(u)|\le1/4\).

## Four through six dates

Use \(D=h/E\) so times are now in units of h/E and
\(\mathbb E x=1\). Any consecutive sublist inherits the
hypotheses. Bounds add on adjacent spans sharing an endpoint.
It remains to exclude short spans with unequal gaps.

* **Four.** An unequal adjacent pair takes more than one.
  The remaining gap takes at least 1/4. The sum exceeds 9/8.
* **Five.** If the first or last pair differs, add the other
  two gaps, which take at least 2/3 together. Otherwise the
  gaps are \(a,a,b,b\), with \(a+b>1\). Both cases exceed 8/5.
* **Six.** An unequal end pair gives more than \(1+9/8>25/12\).
  The remaining pattern is \(a,a,b,c,c\). If b equals just
  one neighbour, \(a+c>1\) and \(b\ge1/4\) suffice. If it differs
  from both, then \(a,c\ge1/3\) by the equal triples at the
  ends and \(b+\min(a,c)>1\) by the unequal ones. A span at most
  25/12 would require \(2\max(a,c)+\min(a,c)<13/12\), hence
  \(1/3\le a,c<3/8\) and \(5/8<b\le3/4\).

For the last box the first four dates already contradict
\(\mathbb E x=1\). The [second check](speed.py) adds to x
the dot products of the five coefficient pairs in FOUR,
divided by 1000, with \(v(2\pi s x)\) at
\(s=a,2a,b,a+b,2a+b\). Each has mean zero. The sum including
x is strictly above one. Above four use the absolute coefficient
sum 2.228. For \(x\in[0,4]\) use steps 1/64, 1/192 and 1/96 in
x, a and b. The second derivative bounds are 2.228 times 40
times the respective squares of 3/2, 8 and 4, since
\(s\le3/2,\ x|\partial_a s|\le8,\ x|\partial_b s|\le4\)
and \(4\pi^2<40\).

Run `python -IB speed.py` with python-flint and assertions on.
The sharp bounds require certainty. We make no claim for n
above six.

## Five different answers with occasional errors

B's [five-operation comparison](README.md) survives a small
error at each date. Keep the same closed predictor and any
five fixed increasing dates. Suppose the intended answers
are pairwise different and each is read correctly with
probability at least \(1-1/160000\). In units of h/E, their
total span T satisfies **T > 7/5**. The error ceiling is a
hypothesis for each date separately.

To see this, purify the preparation and evolve only the
original system. The purifications at two dates
have inner product equal up to phase to the spectral moment
at the lag. Split the fixed measurement into the first
date's target and its complement. At the second date the
first outcome has probability at most \(1/160000\), and at
the first date so does its complement. Cauchy–Schwarz on
each effect bounds the absolute inner product by
\(\rho=2/\sqrt{160000}=1/200\). This holds for every pair.

We need the uniform bound with imperfect moments. For n
equally spaced dates at interval t, the
[lower polynomial](../../return_phase/ENERGY.md) has mean
\((n-1)/(2n)\). Its cosine and sine coefficients at harmonic
\(1\le k<n\) are

$$
 A_k=-(n-k)/n^2,\qquad
 B_k=A_k\cot(\pi k/n)-1/(\pi n).
$$

Indeed the discrete Fourier coefficients of its node values
\(j/n\) and derivative values \(1-n,1,\ldots,1\) at nonzero
k are \(-1/[n(1-e^{-2\pi i k/n})]\) and \(-1\). These fix
the two frequencies k and k−n. Evaluating the polynomial at
the energy times t in the normalized units yields

$$
 t\ge\frac{n-1}{2n}
   -\sum_{k=1}^{n-1}\|(A_k,B_k)\|\,|\varphi(kt)|,
$$

where \(\varphi\) is the spectral moment function. Its slope
has magnitude at most \(2\pi\) because the normalized energy
has mean one. For n = 2 the coefficient norm is below 0.30,
so each individual gap costs at least \(1/4-0.30\rho\).

**Uneven gaps.** If some consecutive gaps a and b have
\(d=|a-b|/[2(a+b)]\ge1/100\), first take \(d\le1/4\).
The three vectors in the unequal-gap proof now have means
of norm at most \(\rho,\rho,\rho/(2\pi d)\), respectively.
The same pointwise certificate gives

$$
 a+b>1-\rho(1.75+1/(2\pi d)).
$$

Add the two remaining single-gap bounds to get T > 7/5.
For \(d>1/4\) the shorter of a and b takes less than a
quarter of their span, so the single-gap bound suffices.

**Nearly equal gaps.** Otherwise let D be the largest
difference between adjacent gaps. The sum of any two
neighbouring gaps is at most \(T/2+2D\) by comparison
with the remaining two. Thus \(D\le(T/2+2D)/50\), or
\(D\le T/96\). Put \(t=T/4\). Actual lags approximate
\(t,2t,3t,4t\) within \(D/2,D,3D/2,0\) respectively.

* Consecutive single gaps step by at most D and bracket
  their average somewhere, including equality.
* The first and last two-gap sums bracket 2t. Stepping
  from one to the other via the middle sum changes the
  sum by at most 2D each time.
* The first gap differs from the mean by at most
  \((D+2D+3D)/4\). Thus the remaining span differs
  from 3t by the same amount.

For n = 5 the coefficient norms are below 0.326, 0.158,
0.089 and 0.041. Using the lag errors and slope gives

$$
 T/4\ge0.4-0.614\rho-2\pi(T/96)
 (0.326/2+0.158+3\cdot0.089/2).
$$

This implies T > 7/5. The [checker](speed.py) verifies the
coefficient bounds and arithmetic of both cases. This is
a worst-case guarantee for errors in the answers. It does
not infer a detector error rate from the books.

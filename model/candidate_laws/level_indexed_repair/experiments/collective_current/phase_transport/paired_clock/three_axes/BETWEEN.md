# Two clocks with the same energy predict different answers

**Level-indexed repair v0.1.** At B on the bounded Level 202
patch, two isolated predictors reproduce every sign we test.
Each uses the least possible mean energy for its proposed
spacing. Even that energy agrees. Ask the same question halfway
between successive groups of three credits and the predictions
separate. No such intermediate query has been made. The final
law remains open.

| Gaps starting at credit 3 | Least dimension | Least average energy in h/T | Positive halfway, averaged over 32 openings |
| --- | ---: | ---: | ---: |
| 1, 1, 1 | 92 | 5 | 1/18 |
| 1, 2, 1 | 62 | 5 | 1/2 |

The last column assumes the energy minimum. Both bounds in
each row can be attained together. The middle gap in the
second row is the long one. The order matters here.

[Including the three intervening issues](contacts/README.md)
separates the two energy budgets on the constant positive word
using operations that B already recorded.

## 2a · What B reads

Use the [same C–B registration and archives](README.md) at
B = 65155. Read X at **every** credit from 3 to 27. It is
positive when the last three operations were payments from
three different neighbours. Read Z from the C mark at every
credit from 9 to 27. The [reader](between.py) checks these
facts directly.

* At credits 3, 6, 9 and 12, X gives a word w of four bits.
  The word repeats through credit 27. X is negative at all
  intervening credits.
* Z is constant within each book. Each of the 16 words appears
  once with each Z in both full panels, one per priority.
  Two further orientations give 16 distinct pairs each.
* On the complete Level 5 comparison the last nine X readings
  are all negative. The repeated word argument does not apply
  to that panel. The [two-receipt comparison](README.md) tests
  what remains of the earlier signal.

Ask a closed quantum predictor to give these answers with
certainty. Each opening may prepare its own state. Use one
fixed joint measurement on a fresh copy at any one query,
one time-independent Hamiltonian bounded below by \(E_0\),
and no further inputs or date label. Only X is scored before
credit 9. Take the same three positive gaps repeating on every
opening, with sum L and \(T=4L\). The dates are hypotheses.
Actual B keeps receiving payments.

## How much memory?

At credit 9 the 32 preparations need mutually orthogonal
supports. Z and the next four X readings at delays
\(0,L,2L,3L\) separate every pair. Unitary evolution keeps
them orthogonal at credit 10. Each of the 30 preparations
with a nonempty word at 9 is orthogonal to **every**
preparation at 10. At one of these four common delays it gives
a positive X while the other gives a negative X. Undo the
common evolution. This proves a lower bound of 62 for any
repeating triple, including mixed preparations.

For equal gaps, the same argument compares 9 with 11. The
nonempty supports at 10 and 11 are also mutually orthogonal
across those dates by translating the comparison of 9 and 10
by one gap. Thus there are three orthogonal sets of 30 and
two more vectors at 9 for the empty words. This raises the
bound to 92.

**Control with one arbitrary schedule shared by all preparations.**
Dropping the repeated gaps lowers the minimum to 48. At a blank credit, 32 orthogonal
states give negative X. At credit 9, 16 orthogonal states give
positive X. The two sets are orthogonal. To attain the bound
use a separate 24-position ring for each Z, with unitary shift
by one position per unit of time. A fixed Hamiltonian generates
this shift by taking phases in the Fourier basis. Read positive
at positions 0, 1, 2, 4, 6, 12, 14 and 20. The other sixteen
starting positions give all sixteen words when queried at
offsets 7, 9, 15 and 17 modulo 24. Use multiples of 24 for
the intervening credits and add full turns to keep all dates
strictly increasing. This control uses no energy restriction.
Allowing the dates themselves to depend on the preparation would
encode the answers. A fixed Z bit and an X bit flipping every unit
would then suffice, by choosing the next later integer of the required
parity at each query.

## Why extra levels cannot lower the energy

For each nonempty w let d be its shortest period in groups,
one of 1, 2 and 4. In units of \(h/(dL)\) write the energy
above the lower bound as x. Divide dL into n fine steps, with
\(n=3d\) or \(4d\) respectively. Different certain answers
at a separation of k fine steps imply

$$
 \mathbb E \exp(-2\pi i kx/n)=0 .
$$

This follows by [orthogonality of supports](../return_phase/EXTRA_LEVELS.md).
The reader checks the witnesses at credits 3 through 27 for
each word. For equal gaps they cover every k from 1 through
n−1. For the other spacing they cover all except k congruent
to 2 modulo 4.

For equal gaps the [full moment inequality](../return_phase/ENERGY.md)
gives \(\mathbb E x\ge(3d-1)/2\), with equality only on
levels 0 through \(3d-1\). For the second spacing use the
[interpolation proof](../return_phase/EXTRA_LEVELS.md)
with period \(n=4d\). At the integer nodes set the gap
\(g=x-p\) to zero on the first and third blocks of d nodes,
and to d on the other two. Set \(g'(0)=g'(3d)=2d\) and
all other node slopes to zero. The node means of p and its
derivative are \((3d-1)/2\) and zero respectively. For both
data lists the sums at j and j+2d agree with the sums at
j+d and j+3d for \(0\le j<d\). Hence the missing frequencies
have zero coefficient. The [interval proof](../return_phase/energy_intervals.py)
checks strict positivity away from the contact nodes for
each d, using 9, 36 and 108 pieces respectively. This gives
the same bound, with equality only on levels

$$
 0,\ldots,d-1,\qquad 2d,\ldots,3d-1 .
$$

In both cases the occupied levels at equality must have
uniform weights. Indeed, take all the dates \(jL\) and
\(jL+L/3,jL+2L/3\) for the first row or \(jL,jL+L/4\)
for the second, \(0\le j<d\), relative to credit 3. Their
differences have vanishing moments. The square matrix of
phase factors on the contact levels with columns weighted
by square roots of probabilities has orthonormal rows.
Its columns have norm one as well.

Thus the least energy in units of h/T is \(6-2/d\) per
nonempty word. The empty one costs zero. For each Z there
are 1, 2 and 12 nonempty words of periods 1, 2 and 4, so
the equal-weight mean is \((4+2\cdot5+12\cdot5.5)/16=5\).

## Constructing both predictors

Use a separate space for each Z and each orbit of w under
rotation. Start in an equal superposition on the stated
levels. A shift by L gives the next word in the orbit.
The d dates \(jL\) give orthogonal vectors. Assign them the
corresponding bits of w and give the orthogonal complement
negative X. In the first row both intermediate vectors per
group lie in that complement. In the second, the vectors at
one and three quarters do too, since all odd moments below
4d vanish. The empty word needs one stationary level per Z.
This uses precisely the dimensions in the table.

## 2b · The missing comparison

At energy equality these answers between marks are forced on
the occupied space. For any pure component the sampled basis
just constructed spans its orbit. A fixed effect giving certain
answers is identity on the positive basis vectors and zero on
the others. This also covers a mixed preparation at equality,
since each component must attain its own lower bound.

In units of L let t be the query delay from credit 3. Put

$$
 D_d(u)=\frac1d\sum_{k=0}^{d-1}e^{-2\pi i k u/d}.
$$

The overlap with the vector at j is \(D_d(t-j)\) times the
average of \(e^{-2\pi i b(t-j)}\) over b in \(\{0,1,2\}\)
or \(\{0,2\}\) respectively. At any half-integer t the latter
factor is 1/3 or 1. Sum the squared magnitudes over the
positive j. Thus the second prediction is nine times the
first, including for the constant positive word, where the
two answers are 1/9 and 1. Averaging over rotations replaces
each bit by its word's positive fraction. The squared kernel
weights sum to one by Fourier orthogonality. Half of all bits
are positive, giving the last column.

## Can another reader test this without knowing L?

**Yes, for the two energy minima, using a steady independent
trigger.** Use the word 1111. The preceding overlaps give the
following positive probabilities at delay t in units of L.

$$
\begin{aligned}
 P(t)&=(1+2\cos(2\pi t))^2/9
      =1/3+(4/9)\cos(2\pi t)+(2/9)\cos(4\pi t),\\
 Q(t)&=\cos^2(2\pi t)=1/2+(1/2)\cos(4\pi t).
\end{aligned}
$$

On fresh copies let another reader trigger the query at
successive marks of its own clock. Each hypothesis must assign
the marks a constant separation, but the two assignments
\(t=a+jr\) and \(t=b+js\) may have different unknown offsets
and rates. Starts must reproduce the alignment for each j.
This test asks for probabilities, so a single binary report
per mark is insufficient.

**Seven exact probabilities suffice if some entries two
places apart differ.** Otherwise keep the two hypotheses
under consideration. A difference two places apart excludes
\(2r\) or \(2s\) being integer for any respective fit. Thus
none of the oscillatory terms is constant. The difference
sequence is a sum of at most seven distinct powers after
combining equal frequencies. The bases are 1 and the conjugate
pairs from r, 2r and 2s in turns. Seven consecutive zeros
would force every coefficient to vanish by the Vandermonde
determinant. The coefficient at 1 is −1/6. Therefore at most
one clock fits. Both can fail.

The exception is real. Take \(r=1/2\) and
\(\cos(2\pi a)=\sqrt{7/8}\). Then P alternates around
1/2 by \(4\sqrt{7/8}/9\). Take \(s=1/4\) and
\(\cos(4\pi b)=8\sqrt{7/8}/9\). Q gives exactly the
same alternating probabilities forever.

**Finite errors.** Suppose N consecutive probability estimates
have simultaneous absolute errors at most e. Let G be the
largest observed difference in absolute value two places
apart and \(g=G-2e>0\). A sufficient separation condition is

$$
 2e+\frac{3}{Ng}<\frac16 .
$$

Indeed the two-place differences for P are bounded by
\((16/9)|\sin(2\pi r)|\) and those for Q by
\(2|\sin(2\pi s)|\). Sum each geometric progression. The
absolute mean of a rotating phase at frequency f in turns
is at most \(1/(N|\sin(\pi f)|)\). Since
\(|\sin(2\pi r)|\le2|\sin(\pi r)|\), the two predicted
means are within \(160/(81Ng)\) of 1/3 and \(1/(Ng)\)
of 1/2, respectively. Their radii sum to less than
\(3/(Ng)\). Allow e on each side for the measured mean.
For example N = 64, G = 0.50 and e = 0.02 separate the
predictions. These are design values. One needs simultaneous
coverage for the whole series since the comparison selects
its largest difference. The [reader](between.py) implements
this necessary test on the mean. Retaining a clock does
not establish a fit to all the individual readings.

This route dispenses with a known period ratio. It still
requires a repeatable, steady trigger, exact energy minima
and access to the predictor between deliveries. Neither the
marks of C nor B's own credit numbers establish these premises.
If the energy is only bounded, use the separate result below.

## How accurately would the midpoint test need to run?

Take the word 1111 for either Z. The query delay is measured
from credit 3. Allow the mean energy on **this preparation**
to exceed its own minimum by up to ten percent and the trigger
to miss the middle by at most \(L/200\). Keep the original
certain answers and their proposed dates exact. The positive
probability is then **below 0.40 for equal gaps and above 0.49
for 1, 2, 1**. This does not require the minimum dimension.

Here \(d=1\), \(\mathbb E x\le1.1\), and
\(F(t)=\mathbb E e^{-2\pi i tx}\). In the equal case, the two
evolved states at 1/3 and 2/3 are orthogonal and both give
negative X. At the middle they account for at least
\(2|F(1/6)|^2\) negative probability. In the other case the
initial state gives positive X, so the positive probability
is at least \(|F(1/2)|^2\). For a mixture use a purification,
with the same measurement and evolution on the clock alone.

The following lower bounds hold for \(x\ge0\), with
\(u=2\pi x/3,\ v=\pi x/2\).

$$
\begin{aligned}
 \cos(\pi(x-1)/3)+\tfrac34(x-1)
 &+\tfrac{25}{36}\cos u+\tfrac29\cos 2u
 +\tfrac{19}{100}\sin u+\tfrac1{20}\sin 2u \ge 0.66,\\
 \cos(2v)+\tfrac52(x-1)
 &+\tfrac{15}8\cos v+\tfrac58\cos 3v
 +\tfrac52\sin v-\tfrac3{10}\sin 3v \ge 0.99 .
\end{aligned}
$$

Each trigonometric part repeats within six units and the
linear terms increase. Summing the absolute coefficients
times squared angular frequencies bounds both absolute second
derivatives by 48. On [0,6] the reader checks every grid point
of step 1/64 with interval arithmetic. The margin exceeds the
linear interpolation error \(48/(8\cdot64^2)\).

In the first inequality the last four terms average to zero
by the measured lags for equal gaps. In the second the same
holds for 1, 2, 1. Thus the respective overlap magnitudes
are at least 0.585 and 0.74. A trigger displacement of at most
1/200 changes each by at most \(2\pi\mathbb E x/200<0.035\).
Inserting 0.550 and 0.705 gives the stated separation.

**Control for a held bit.** At the midpoint the last completed
credit is 4. Repeating its negative answer would pass the
upper bound for equal gaps. Also query at \(t=1/8\) on a fresh
copy. The last completed credit is then 3 for both spacings.
A held bit gives positive with certainty. At the two energy
minima P gives \((3+2\sqrt2)/9\) and Q gives 1/2.
This tests a copy of the last credit, even when there have
been intervening issues.

For a test, identify the same endpoints and use a separately
calibrated instrument to trigger the fixed query without
waiting for a receipt. One must also test
isolation, the energy condition and timing uncertainty. A
clock mark delivered with another payment supplies none of
those guarantees by itself. The energy here belongs to a
predictor. It cannot yet serve as a particle rest energy.

Run `python -IB between.py` with python-flint. The spectra
and probability calculations use the existing records only.
The interval checks certify the inequalities. The numerical
Fourier replay checks the constructions independently.

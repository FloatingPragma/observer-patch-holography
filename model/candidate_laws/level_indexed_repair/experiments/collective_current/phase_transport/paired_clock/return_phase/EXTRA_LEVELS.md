# Can extra clock levels lower the energy?

**For the repeating 1, 1, 4 spacing the minimum is still
\(9.5\,h/T\) above the lower energy bound.** No restriction on
dimension, discrete spectrum or return of the clock state is
needed. For the 1, 1, 2 spacing the answer changes. Twelve
levels cannot predict these readings at that spacing. The
[extra memory calculation](BOUND.md) gives sixteen at
\(7.5\,h/T\). Thus the [test below 9.5](SPACING.md)
for equal gaps needs its restriction to the smallest predictor.

| Proposed gaps in one triple, in any order | Least mean energy above the lower bound in units of h/T | Levels sufficient |
| --- | ---: | ---: |
| 1, 1, 1 | 11/2 | 12 |
| 1, 1, 2 | 15/2 | 16 |
| 1, 1, 4 | 19/2 | 12 |

These are separate conditional predictions for Level-Indexed
Repair 0.1. The final law remains open. No energy or proper
duration was measured. The table covers three choices of clock
shape. For arbitrary unequal gaps the [general lower
bound](UNRESTRICTED.md) is 6 in these units.

## 2a · What the reader distinguishes

Take the 24 books of register 65180 on the bounded Level 202
patch in the [local comparison](SPACING.md). Use the same
two labels at each receipt, the payer slot and position in the
current intake. Assume an autonomous predictor with one
time-independent Hamiltonian bounded below by \(E_0\).
A fixed measurement must give the correct labels with certainty
on a fresh copy at any of the specified dates. No payments,
date inputs or feedback help it after preparation. The input
may be mixed. At a fixed apparatus setting, different starts
may use different preparations.

Suppose three positive gaps repeat, in the ratios in one row.
Let L be their sum and \(T=4L\). Take a unit \(\delta=T/N\),
where \(N=12,16,24\) respectively. The gaps have the integer
lengths in the table in these units. Two starts at different
positions modulo twelve give different answers at some common
delay among \(0,L,2L,3L\). These comparisons use actual records
through credit 27. The [checker](energy_intervals.py) enumerates
all pairs of starts in credits 1 through 18 less than T apart
and checks those delays directly on each book.
For example, at gaps 1, 4, 1 the first thirteen positions
miss lag 20. Positions 3 and 14 occur at 5 and 25 in fine
steps from the first and supply that comparison.

Write \(X=(E-E_0)T/h\) for the dimensionless energy in the
preparation's spectral distribution. For any lag \(k\delta\)
where answers differ at a common delay,

$$
 \mathbb{E}\exp(-2\pi i k X/N)=0.
$$

Indeed the two supports at the query are orthogonal. Undo the
common evolution. Each vector in the initial support is then
orthogonal to its translate by that lag. Taking the expectation in the preparation gives
the stated moment, up to a common phase that cancels at zero.

For N = 12 and 16 the lags include every k from 1 to N−1.
For N = 24 they include all those k except 3, 9, 15 and 21.
For example, align the first two small gaps of the last row
at the start. The twelve dates modulo 24 are \(6j+r\) for
\(0\le j<4,\ 0\le r<3\). Taking differences in either order
around the cycle gives the five residues 0, ±1, ±2 modulo six.
The extra marks allow crossings of the cycle boundary. No
periodicity of the hidden quantum state is used.

## Why the first two bounds are sharp

With every moment through N−1 zero, the [uniform moment
inequality](ENERGY.md) gives \(\mathbb E X\ge(N-1)/2\).
A uniform coherent superposition on levels \(0,\ldots,N-1\)
in these units visits N orthogonal Fourier positions. Assign
the twelve sampled positions their recorded labels. For N = 16
the remaining four positions can have any answer. At a fixed
setting, rotation by a whole triple supplies the other starts.
This construction works for the repeated word. The energy
argument only needs the measured finite window.

## A bound with four moments missing

For N = 24 take a real trigonometric polynomial p of period
24 and degree at most 23. Specify \(g(x)=x-p(x)\) at the
integer nodes \(0\le j<24\) as follows.

* \(g(j)=0\) for residues 0, 1, 2, 3 modulo eight, and 4 otherwise.
* \(g'(0)=12,\ g'(12)=4,\ g'(20)=8\). All other node derivatives vanish.

Here are explicit coefficients. Write \(\omega=2\pi i/24\).
Let \(Y_k,D_k\) be the discrete Fourier coefficients of the
**values and slopes of p**, using weights \(e^{-jk\omega}/24\).
For \(1\le k<24\) take

$$
 c_k=((24-k)Y_k+D_k/\omega)/24,\qquad
 p(x)=19/2+2\operatorname{Re}\sum_{k=1}^{23}c_k e^{k\omega x}.
$$

Indeed the modes k and k−24 add to \(Y_k\) on the grid
and their derivatives add to \(D_k\). The values sum to
228 and the derivatives to zero, as required at frequency
zero. For either list of data, summing entries j, j+8 and
j+16 gives the same answer for j and j+4 when \(0\le j<4\).
This cancels the Fourier coefficients at odd multiples of
three. Thus every nonconstant term has zero expectation.

**Sign on the full real interval.** The [interval proof](energy_intervals.py)
uses Arb ball arithmetic. It proves \(g\ge0\) on [0,24] with
zeros only at the twelve stated nodes. It starts with all
24 closed unit intervals. For a piece with centre t and
half-width r use \(M=2\sum |k\omega|^3|c_k|\), a uniform
bound on the third derivative of g. Accept the piece if any
of the following strict bounds holds.

1. \(g(t)>r|g'(t)|+r^2|g''(t)|/2+r^3 M/6\).
2. Its left endpoint is zero and \(g'(t)>r|g''(t)|+r^2M/2\).
3. One endpoint is an exact double contact and \(g''(t)>rM\).

Taylor's theorem gives positivity in the first case, strict
increase from zero in the second and strict convexity from
a zero with zero slope in the third. Otherwise bisect and
require both halves to pass. Endpoints are exact dyadics.
An unresolved interval fails the check. The reference run
covered the domain with 178 pieces. Periodicity of p extends
the bound to all \(x\ge0\). Therefore

$$
 \mathbb E X\ \ge\ \mathbb E p(X)=19/2.
$$

Equality puts all probability on \(r+8j\) for
\(0\le r<4,\ 0\le j<3\). The twelve rows of phase factors
at the sampled dates, with columns multiplied by the square
roots of these probabilities, are orthonormal by the lag
conditions. Unit column norms give equal weights. Conversely,
the [twelve-level construction](SPACING.md) on these energies
attains the bound.

**Imperfect answers.** Suppose every tested label pair is
predicted with probability at least \(1-\epsilon\) at its
specified date, \(0\le\epsilon\le1/2\). For any witnessed
difference, test the first answer against all others. Insert
the two effects summing to identity between the evolved copies
of the square root of the preparation. Cauchy–Schwarz bounds
the magnitude of the moment by
\(\sqrt{uv}+\sqrt{(1-u)(1-v)}\), where \(u\ge1-\epsilon\)
and \(v\le\epsilon\). This is at most
\(2\sqrt{\epsilon(1-\epsilon)}\). The checker verifies
\(2\sum |c_k|<22.1\), so the last row still requires

$$
 \mathbb E X\ge9.5-44.2\sqrt{\epsilon(1-\epsilon)}.
$$

This sensitivity test assumes the proposed dates exactly.
A single observed label cannot establish the error probability.

## 2b · Are the timings consistent with the other readers?

Yes, on the four [matched preparations](../period_bounds/README.md)
with the standing comparison. The [date check](extra_memory.py)
includes every permutation of 750, 750, 1500 with B and C
uniform or sharing that pattern. One can also average the
dates for 1000, 1000, 1000 and 500, 500, 2000. All strict
precedences survive. A, B and C keep their respective dates
across the four preparations. This leaves the other readers
free to change theirs.

Run `python -IB energy_intervals.py` in the project environment
with python-flint and assertions enabled, then
`python -IBS extra_memory.py`. The first checks the
recorded lags and the continuous inequality. The second checks
the joint orders. Neither establishes that the payments form
an isolated clock or that the predictor's energy belongs to
a particle.

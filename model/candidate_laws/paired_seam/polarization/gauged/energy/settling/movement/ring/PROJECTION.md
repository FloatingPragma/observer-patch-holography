# How to check the five-home forecast

The [observer inequalities](README.md) require only earlier
records. The calculation here asks separately how large the
guarantees will be if the declared law supplies those records.
The [report](experiment.py) uses the deposited carrier and
the actual coefficient of the local energy interaction.

## Retain all active occupations

Use $J$ for second quantization on the fourth exterior power
of the ten active modes. The [implementation](world.py) forms
each annihilator by signed deletion from an ordered list.
Let $A_i$ be the one-body matrix on these modes with on-site
terms at $i$ and half of each incident hop. In ordinary,
opposite order the mixing is $(-M,M)$. The Wilson term flips
the parity. Use the same spin frames throughout one comparison.

At each home on the ring the fixed spectators have trace
$-S+M$. The outside neighbour has trace $-S$. With the
self weight 1 and neighbour weights $1/3$, the shared trace
is $\tau=-2S+5M/3$. Write $a=1-\lambda\tau$ and restrict
the sharing matrix $G$ to the ring. Up to a common scalar the
matter contribution before restoring link shifts is

$$
 a\sum_i J(A_i)+\lambda J(X)
 -\frac{\lambda}{2}\sum_{ij}G_{ij}
 \left[J(A_i)J(A_j)-J(A_iA_j)\right].
$$

The subtraction removes a contraction within the active
modes. Contracting one fixed spectator instead gives the
trace correction in $a$ and the exchange $X$. All reachable
occupied spectators in this component have ordinary parity.
Only opposite active endpoints couple through them. For
endpoints $i,j$ and a common occupied intermediate spin $r$,
the two half shares give weight
$(G_{ij}+G_{ir}+G_{rj}+G_{rr})/4=(G_{ij}+5/3)/4$ on
$T_{ir}T_{rj}$, where $T$ is the native spin transport.
The on-site spin diagonal cannot connect to another spin.
The extra mode at B lies beyond the active stars.

Restore the electric shifts on each term with at most two
hops. There are no chords and no two sites share an outside
neighbour. Two possible changes with the same divergence
differ by a circulation. Each leaves at least three links
unchanged, so they share at least one unchanged link and
the difference vanishes. The code solves for the unique
translation of the last-link label by majority and checks
the remaining changes. This argument also covers an
intermediate index of $A_iA_j$.

Let $F_i$ be the diagonal half share of all incident electric
prices at home $i$, including the prepared exterior. The
variable electric contribution is

$$
 a\sum_{\text{internal }e} f(e)
 -\frac{\lambda}{2}\sum_i \{J(A_i),(GF)_i\}.
$$

Apply $G$ to the full price shares before restriction. Every
other face changes monitored links and cannot survive even
in a product with one hop. For the retained face write $U$
for translation of circulation by one. Its contribution is

$$
 -\tfrac12(U+U^\dagger)
 \left[aI-\tfrac{\lambda}{3}\sum_i J(A_i)\right].
$$

The shift commutes with the lifted hops. The coefficient
$1/3$ follows from the equal fifth shares and row sum $5/3$
on the face. The projection preserves both directions of
the shift, all double occupations and all circulation words.

### Optional field interaction

For the [matched rule](../../../field_clocks/README.md)
add the ordered field products on this same sector. Let
$p_i$ be the variable half price of the two internal links at
$i$, $b_i=p_i-(U+U^\dagger)/10$ and $e$ the fixed exterior
half prices on the whole sphere. Keep

$$
 -\frac{\lambda}{2}\left(\sum_{ij\in\mathrm{ring}} K_{ij} b_i b_j
       +2\sum_{i\in\mathrm{ring}} (Ke)_i b_i\right).
$$

External face shifts can return only in opposite pairs
on the same face and contribute a scalar. The remaining
terms retain the price on either side of a shift. Vacancies
make the five prices unequal, so the cancellation for a
pure circulation does not apply.

## Finite checks and numerical errors

The [filled determinant estimate](../../TRANSFER.md) bounds
the residual after subtracting the individual mean in each
basis word by $100\sqrt n$ on a sphere with $n$ homes.
Empty and doubly occupied slots still have absolute trace
at most the ordinary value. The row, electric price and
face bounds are unchanged. For the matched interaction
the purely electric square is diagonal. The absolute row
sum of $K$ is below two. The electric and magnetic shares
have norms below 14 and at most $3/5$ respectively.
Hence the extra off-diagonal contribution per column is at
most $\lambda n(2\cdot14\cdot0.6+0.6^2)<5\sqrt n$
for $n\le5120$. The four original estimates sum to less
than $74\sqrt n$, so the same bound applies.
Sum the squared bounds for all
2730 columns and telescope $k$ equal checks. The amplitude
error between the surviving contraction and the projected
unitary at exposure $t$ is at most
$5000\cdot2730\,n t^2/k$. Use $k=2^{64}$ for the early
exposure and twice that many for its double. This is a
sufficient check count from a loose estimate.

For the projected matrix $H$, take fifteen approximate
eigenvectors $V$ and nominal energies $E$. Reorthogonalize,
diagonalize on that space and compute the residual
$\rho=\|HV-VE\|_F$. The code allows for replacing the
computed columns by their orthonormal polar factor using
$\|V^\dagger V-I\|_F$ and the maximum absolute row sum
of $H$. It adds $10^{-9}$ and rejects values above
$10^{-7}$. These are floating-point checks. They do not
certify exact arithmetic or spectral completeness.

For the launch isometry $L$ put $Z=V^\dagger L$. Integration
bounds the error in evolving $V$ by $t\rho$. The same
holds backwards. In the launch compression, the term
inside the span and the two cross terms therefore cost
at most $3t\rho$ together. The fourth term costs at most
$\|L-VZ\|^2$. Thus use $Z^\dagger e^{-itE}Z$ with these
errors and the finite-check error. For one angular return
use the omitted weight of that input alone. Subtracting a
common energy from $E$ changes neither comparison.

The prediction for the eventual *reported lower bound*
must allow the difference between the computed centre
and noisy data as well as the reader's error allowance.
If this difference is bounded by $s$ including sampling,
allow $2s$ in each angular deficit and twice the root
mean square of $s$ in the transformed amplitudes. For the
localized matrix reduce the least singular value by an
additional $s$ and charge $(2+2r+s)s$ for the square, with
$r$ the reader's sampling radius. Maximize the resulting
lower bounds over the grid. The eventual reader maximizes
its own scores over that same grid.

For the single-vacancy bound use only the first five
columns. The norm on words containing a double is bounded
by the operator norm of those rows of $V$, plus the initial
norm outside the span and the time times the residual.
Pass to the complementary probability and subtract the
finite-check error in amplitude. On the single route use
one column and bound the far amplitude directly by its
norm on the far words, the omitted initial norm for A,
the residual term and the check error. These two estimates
cover the entire stated time interval.

## Independent checks

* [Exterior determinants](test_world.py) keep the native
  two-spin component on Level 1, use four arbitrary occupied
  orbitals and three Fourier characters of the loop. Each
  link then has the uniform price mean. A crossing of the
  last link contributes its character, testing the sign
  of the electric shift. The expectation agrees up to the
  same discarded scalar. Freezing three more occupations
  and circulation also recovers the first-contact matrix
  at three windings on each level.
* [The direct computation](replay.py) in the full records
  report evolves all 2730 words. A cyclic shift moves the
  last site past the other occupations with the exterior
  sign and transports each spin in its supplied frame.
  Every orbit has length five since four occupations cannot
  be uniform over five sites. Fourier combinations give
  five blocks of size 546. The script checks the residual
  of each block in the original matrix before using it.
  The readers see only the calculated early means. The
  later projections check both strict and inclusive tests.
  This comparison uses ideal projected evolution. The
  finite-check and sampling allowances above enter the
  main forecast separately.
* [Asymmetric controls](test_predict.py) exercise the
  two readers on lossy transitions with hidden return
  paths, errors in the signs, a directed step and broken
  reciprocal copies. Neither prediction uses the rotation
  of the test sphere.

# Do the eight angular channels carry a spin representation?

**Both chiral spinors restrict to exactly the same representation of the
60 proper rotations as the eight vector channels.** This holds for a
particular lift into $\mathrm{Spin}(8)$ that we can prove exists. It also
means that testing these rotations alone cannot tell the three roles
apart. An interaction between independently measured channels would
supply a stronger test.

[Reader](triality.py) · [Characters, generators and measured errors](triality.json)
· [Checks](test_triality.py) · [Angular calibration](../exchange/DEPTH.md)

## 1 and 2a · Where the eight come from

Receiver 14 has the [delivered bearing histories](../radar/SUPPORT.md)
after consent on L0. This retrospective test checks the same 304
settlements and 6,080 seals. The comparisons here use just the 48
common-error sweep arms. Their 24 sign differences are controls on a
fixed preparation. Each origin has its own reference period
$\pi/(6\ln 3)$ per active write.

Use the imaginary triplet reports on writes 2 and 3 to infer the angular
operator, with the branch, action and conserved mode assumptions of the
angular fit. Orient the corner channels by the signs of the null vector.
The recovered unit direction Gram matrix $G$ agrees to $7.17\times10^{-15}$
with entries in $\{1,-1,p,-p\}$, $p=1/\sqrt5$. Use these exact entries
for the finite symmetry calculation. Let $J$ exchange each corner with
its antipode and $P_1$ project onto constants. The angular projectors are

$$
P_3=G/4,\quad P_5=(I+J)/2-P_1,\quad P_{3'}=(I-J)/2-P_3.
$$

They agree with the measured spectral projectors to $6.50\times10^{-15}$.
The respective fitted eigenvalues are $5-\sqrt5,\ 6,\ 5+\sqrt5$.
Removing the constant and slow three leaves $W=5\oplus3'$.
The calibrated second-write differences, projected onto $W$, have
**rank eight**, with smallest singular value 0.57735. This is a rank
over controlled launches.

### A separate observable check of the rotations

Each oriented launch reconstructed from the loop reports is a signed
difference of two corner vectors in the twelve-channel basis, divided by
three. A rotation takes launch $i$ to $\epsilon_i$ times launch $i'$.
For every nonidentity rotation compare the electric closing half-differences
$H_{ij}(k)$ with $\epsilon_i\epsilon_j H_{i'j'}(k)$ on writes 1–25.
Use only entries where all four edge labels have measured launches.

| Comparison on the same 543,600 overlapping entries | Largest discrepancy |
|---|---:|
| Carry both orientation signs | $8.89\times10^{-15}$ or less |
| Ignore both orientation signs | 0.71373 |

These entries reuse the same records. This is covariance of a particular
measured response. Extending it to all preparations or all features of
the repair process would need a separate argument.

## The exact finite implication

A face ordered at its three corners determines a Gram-preserving
permutation uniquely. The reader enumerates all 120 ordered faces,
keeps the 60 orientation-preserving images, then finds generators
$x,y$ of this entire group with $x^2=y^3=(xy)^5=1$. By the
[ATLAS presentation of $A_5$](https://brauer.maths.qmul.ac.uk/Atlas/v3/pres/A5G1-P1)
this is $A_5$. Tracing each projector against the permutations gives
the table below. Write $\phi=(1+\sqrt5)/2$. The last column describes
the four rotation planes of $W$ in units of $2\pi/n$ for order $n$.

| Order | Count | Slow 3 | 5 | Other 3 | $W$ | Plane numerators |
|---:|---:|---:|---:|---:|---:|---|
| 1 | 1 | 3 | 5 | 3 | 8 | 0,0,0,0 |
| 2 | 15 | −1 | 1 | −1 | 0 | 0,0,1,1 |
| 3 | 20 | 0 | −1 | 0 | −1 | 0,1,1,1 |
| 5 | 12 | $\phi$ | 0 | $1-\phi$ | $1-\phi$ | 0,1,2,2 |
| 5 | 12 | $1-\phi$ | 0 | $\phi$ | $\phi$ | 0,1,1,2 |

**The lift.** The determinant character is trivial because the relations
force any homomorphism to $\{\pm1\}$ to be trivial. Thus the orthogonal
action on $W$ lies in $\mathrm{SO}(8)$. A half-turn on two orthogonal
planes lifts to a product of two commuting Clifford half-turns, each
squaring to $-1$. Either lift of $x$ therefore squares to $+1$. Choose
the sign of a lift of $y$ so its cube is $+1$. Then choose the sign of
the lift of $x$ so the lifted product has fifth power $+1$. All three
defining relations hold. This gives a homomorphism, unique because
two lifts differ by a sign character. The vector action is faithful by
the table. The lifted subgroup has order 60. The full preimage in
$\mathrm{Spin}(8)$ splits as $A_5\times\{\pm1\}$.

**The two spinors.** Use the [half-spin weights in Woit's notes, p. 5](https://www.math.columbia.edu/~woit/LieGroups-2012/spinors.pdf#page=5).
For plane numerators $r_j$, the standard lift raised to $n$ gives
$(-1)^{\sum r_j}$. For the opposite lift add $n$ to the exponent.
With sign choice $(-1)^b$ preserving the order, the two weight lists,
in phase units $\pi/n$, are

$$
bn+\sum_{j=1}^4 \epsilon_j r_j \pmod{2n}
$$

for even or odd numbers of minus signs. For every row both lists equal
the vector list $\{\pm 2r_j\}$ with multiplicities. The fixed plane
allows either parity. Reversing individual plane orientations does not
affect this conclusion. The reader verifies the lists using integers
and evaluates the characters as exact pairs $a+b\phi$.
Consequently $8_v,8_s,8_c$ are isomorphic over this finite subgroup,
including as real modules with the [real half-spin forms](https://math.ucr.edu/home/baez/octonions/node7.html).

Eight by itself would not give this result. The same slow three plus
five trivial lines would have a single half-turn plane and both lifts
of the involution would have order four. Conversely, exchanging the
two three-dimensional bands in our calculation merely exchanges the
two order-five rows. The measured eigenvalues identify which three
was removed.

## 2a and 2b · What could distinguish the interpretations?

* The real commutant on $W$ has dimension two, from the average of
  $\chi_W^2$. Its basis consists of the two projectors. No linear
  $J_0$ in it squares to $-I$. A nontrivial continuous orthogonal phase rotation
  commuting with all of $A_5$ would need another degree of freedom,
  for example a second copy carrying an independent quadrature.
  The two different eigenvalues also exclude unbroken full
  $\mathrm{Spin}(8)$ isotropy of this particular fitted angular operator
  on one eight.
* There are **nine** invariant trilinear forms, since the average of
  $\chi_W^3$ is nine. To test a [normed triality](https://math.ucr.edu/home/baez/octonions/node7.html)
  identify two separately prepared inputs and a third calibrated output.
  Check bilinearity and the prediction $\|B(x,y)\|^2=\|x\|^2\|y\|^2$
  on withheld combinations with a fixed normalization. A single
  response covariance leaves the interaction undetermined.
* There is a concrete place to look for an independent input. The
  twenty delivered home addresses have permutation character
  $(20,0,2,0,0)$ in the table order. Taking its inner product with
  the two upper characters gives one copy of each. Thus scalar
  reports from all homes could in principle supply a second $W$.
  Check its response to the same launches, with the active read
  mask recorded separately from the outcome signs.
* The sweep has 96 active binary hand signs on write 1, no further
  active signs on 2–25, and zero sign differences between matched
  arms through 25. The [two-frequency hand](../README.md) is a separate
  instrument. No transformation law mapping its readings, the held
  probe polarity or a binary choice to the missing spinor inputs has
  been measured. This control concerns the held sweep alone.

The conclusion concerns angular response records. It supplies no
fermion statistics, physical transverse dimension, continuous rotation
symmetry of the full law, or identification of a string.

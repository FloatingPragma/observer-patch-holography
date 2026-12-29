# Can a cluster carry a conserved reading by changing shape?

Consider any finite group of changes in holdings and
next doors. Let it split, spread and recombine in
ordinary repairs on a regular region of contacts.
No bound on the number of constituents is needed.

**If the group can move arbitrarily far while staying
bounded in size and leaving no change in holdings or
doors behind, every conserved additive reading of
those holdings and doors gives it zero excess.** Here
size means extent in the contact chart. The result
allows an arbitrary changing background and does not
require even one repeat of the pattern. A finite test
below can already prevent escape from a given region.

This is a calculation on [level-indexed repair v0.1](../../../SPEC.md).
The final law remains open. The result restricts one
[description of charge](../../particle_identification/charge/CLASSIFICATION.md).
It does not exclude a measured response to a reversed
field. An extended field, a change in retained records
or a path through an irregular part of the sphere need
separate tests. The contact coordinates are addresses.
They supply no physical distance or proper time.

## 1 · What is conserved

Use the [finite differences](LIFT.md#a-necessary-condition-for-compact-motion)
of two histories. During the comparison, require the
differences of payments and their affected contacts to
lie inside the regular chart, with no outside injection
or collection of differences. Extend them by zero.
An infinite chart only supplies coordinates for this
calculation. No periodicity or uniformity of the ordinary
traffic is assumed.

At each comparison take the change in spendable units
$d$, the shortest signed change in next door $q$ and
the ordinary next door $h$. Subtract the arrivals due
to the signed advances to form $K=d+q-I_h(q)$. The
cyclic payment identity gives

$$
K_{\rm later}-K_{\rm earlier}=(A-3I)W
$$

for finitely supported integer turns $W$, with $A$ the
adjacency operator. If $K=(A-3I)k$ with finite integer
$k$, the two openings differ by signed payment counts
$q+3k$. Every conserved additive reading in the stated
class then agrees by telescoping. This identity does
not require a legal payment sequence between the openings.
For this telescoping step on a finite chart, require
the support of the recovered turns and their affected
contacts to lie in its regular interior as well.
The [integer sweep](lift.py) can check this containment.

### A test that keeps all the integer information

Write a site as $m(1,-1)+n(2,1)+s(1,0)$ where $s=0,1$
labels the two lanes. Encode the two lists of coefficients
of $K$ by Laurent polynomials $K_0,K_1$ with monomials
$X^mY^n$. Put $B=1+X+Y$ and $B^*=1+X^{-1}+Y^{-1}$.
An odd site has three even neighbours at offsets
$(0,0),(1,0),(0,1)$ in the new coordinates. Thus

$$
L=A-3I=\begin{pmatrix}-3&B\\B^*&-3\end{pmatrix},
\quad D=BB^*-9,\quad H=3K_0+BK_1.
$$

Applying $L$ to a vector $W$ contributes $DW_0$ to
$H$. Make the following substitution in $H$ and call
the resulting rational function $F$.

$$
X=-\frac{(t-1)(2t-1)}{t+1},\qquad
Y=-\frac{(t-1)(t-2)}{t(t+1)}.
$$

Direct substitution gives $D=0$, so $F$ is conserved.
The variable $t$ is a formal parameter.

**Conversely, if $F=0$ identically, $K=Lk$ for a finite
integer vector.** To see this, clear the negative powers.
As a quadratic in $X$ the polynomial

$$
XYD=(Y+1)X^2+(Y^2-6Y+1)X+Y(Y+1)
$$

has discriminant $(Y-1)^2(Y^2-14Y+1)$. The last factor
has simple roots, so the discriminant is not a square
in the rational functions of $Y$. The substitution for
$Y$ is nonconstant, so it preserves that rational function
field as a subfield of the functions of $t$. The quadratic
is therefore the minimal equation for $X$ there, up to a
nonzero multiple. If $F=0$, the quadratic divides the
cleared $H$ over that field. Its coefficients have no
common polynomial or integer factor. Gauss's lemma gives
divisibility over the integers, and after undoing the
monomials $D$ divides $H$ in the integer Laurent ring.

The same applies to $J=B^*K_0+3K_1$ since
$3J=B^*H-DK_1$. Thus the substitution also kills
$J$ when it kills $H$. Multiplying out gives
$L(H/D,J/D)^{\mathsf T}=K$, as required.

### The extent constraint

Suppose $F$ is nonzero. Its order at a point is the
multiplicity of a zero, negative for a pole, and zero
at an ordinary nonzero value. At infinity use $1/t$.
Each monomial has the following orders under the
substitution.

| Coordinate $c$ | Point with order $c$ | Point with order $-c$ |
| --- | --- | --- |
| $m$ | $1/2$ | $\infty$ |
| $n$ | $2$ | $0$ |
| $m+n$ | $1$ | $-1$ |

Adding terms can raise the smallest order through
cancellation. It cannot lower it. For each row let
$u,v$ be the two orders of the conserved $F$. At
**every** comparison the support of $H$ must satisfy

$$
\min c \le u,\qquad \max c \ge -v.
$$

These six numbers stay finite and fixed as the shape
changes. With bounded widths the inequalities bound
both ends of each coordinate. Forming $K$ and then
$H$ enlarges the original support by only a fixed
neighbourhood. Therefore a bounded group escaping
arbitrarily far would have to give $F=0$. The converse
above then proves the stated restriction. The argument
also applies between two finite cuts whenever a proposed
later footprint violates any one of the inequalities.

## 2a and 2b · A control the nearby readers can distinguish

Take the [incomplete launches](README.md) in A. Displacing
stock alone in the positive direction gives
$H=3(1-Y^{-1})$. Changing just the two doors gives its
negative. With the negative preparation the corresponding
expressions are $\mp 3(1-Y/X)$. None vanishes identically.
For each, the extreme orders in the table are attained
without cancellation. Where the exponents tie, the
two monomials have ratio $-1$ at the indicated point.
Consequently the three coordinate ranges of the later
$H$ must still contain the original ranges. For example
the positive stock preparation requires $m$ to bracket
zero and both $n$ and $m+n$ to bracket $[-1,0]$.
This does not require the original stations to retain
the difference. A widening pattern could surround them.

Use the [same endpoint and local calibration](LIFT.md)
on the [original books](passage.json.gz). These are
additional calculations on existing records. In all
24 incomplete Level 202 preparations at comparison four
the reconstructed $F$ equals the predicted nonzero
function and all the ranges contain the required
intervals. On the other 408 comparisons at four and
eight on the full Level 5 sphere and Level 202 windows
the function vanishes. The [integer sweep](lift.py)
agrees on all 432. A zero result alone does not identify
a moving pattern. Even a blank passes.

Run `python enclosure.py` to check the readings by
exact rational arithmetic. For nonempty $H$ let $r$
be the sum of its widths in the three coordinates.
Remove from the substituted monomials their common
powers of $2t-1,t-2,t-1$ using the respective coordinate
minima, and of $t,t+1$ using minus the maxima of $n,m+n$.
The remaining polynomials have degree at most $r$.
Their sum vanishes identically if it vanishes at all
$r+1$ integers from 3 to $r+3$. For empty $H$ the
answer follows immediately. [Reader](enclosure.py)

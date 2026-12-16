# Can an uncorrected charge attain the same threshold?

[Protocol](FIELD_PLAN.md) · [Calculation](uncorrected.py) ·
[Controlled price](ENERGY.md) · [Motion](VOLUME.md) ·
[Scalar identities](Circulation.lean)

**No on this cell.** Keeping all the writes from
coherent exchanges puts the lowest energy strictly
between 3.1955 and 7.04 work units. Correcting every
field to a shortest route attains .7389511. Both
comparisons use the same sum of simultaneous internal
exchanges. The registered layer schedule and recorded
fair attempts are separate instruments.

## Minimum over a specified family of controllers

Use the [two mouth preparations](README.md) separately,
one lower on a cell of vacancies, blank internal
field at launch port $o$. Let $B$ be the port incidence
matrix, positive at the tail. A field in units of three
at terminal port $i$ has integer record $n$ satisfying
$Bn=e_o-e_i$. Price this record by $\|n\|^2/2$.
Each port carries a Hilbert space of such reports,
possibly with extra memory. Require unitary maps
between neighbouring fibres. Use kinetic form
$6g\sum_{ij}\|\psi_i-U_{ij}\psi_j\|^2$ over
undirected edges with $g=\pi/4$. Extra terms must
be nonnegative. Hold all external references fixed.

The electric price is at least $d(o,i)/2$. Indeed,
pair the divergence with the distances from $o$.
Their differences on edges have magnitude at most one,
so $d(o,i)\le\sum|n_e|\le\sum n_e^2$. The kinetic
term is at least the scalar port form on the twelve
norms $\|\psi_i\|$ by the reverse triangle inequality.
Thus the [twelve-port ground price](ENERGY.md) is a
lower bound on the whole class. A port with one
chosen shortest field, and a uniform fibre on the
finite reflected bank, attain equality. This prices
the specified operator. The controller's supply,
gate complexity and storage need their own accounting.

## The ordinary writes cost strictly more

Remove the counter and controller. Each crossing of
edge $e=ij$ takes $n$ to $n+e$ in the head fibre,
using $e$ also for the corresponding coordinate vector.
No other link changes. This implements the [dressed
swap](../../../../reciprocal_seam/electric.py) on
the one-lower sector. Work in the component of the
blank launch. For a normalized finite preparation
write $a=\psi_i(n)$ and $b=\psi_j(n+e)$ on aligned
copies, extending amplitudes by zero. Define
$K=\sum|a-b|^2$ over these pairs and
$U=\langle\|n\|^2\rangle$ over the port and field
probabilities. The angular energy is $gK+U/12$.
Every vertex has five edges, hence
$\sum\operatorname{Re}(\bar a b)=(5-K)/2$.

Let $P$ be the orthogonal projection onto $\ker B$.
It has rank 19. Its diagonal is the constant
$p=19/30$ by edge transitivity. The code checks
both claims over the rationals. For a given pair put
$x=(Pn)_e$, $y=x+p$. The head reading is $y$.
Expansion gives

$$
p\operatorname{Re}(\bar a b)=
\operatorname{Re}((\bar a-\bar b)(yb+xa))
+y|b|^2-x|a|^2 .
$$

The last two terms sum to zero. At each port they
give the negative divergence of $Pn$ there.
Moreover $\sum(x^2|a|^2+y^2|b|^2)\le U$, since
each report contributes only the incident coordinates
of its projected field. Cauchy-Schwarz therefore gives

$$
p(5-K)/2\le\sqrt{2KU}.
$$

In particular $K=0$ is impossible for a normalized
finite-energy preparation. For $K\le5$ the energy
is at least $gK+\beta(5-K)^2/K$ with
$\beta=p^2/96$. Minimizing this scalar function
and converting to work gives

$$
6\langle H\rangle\ge 60(\sqrt{\beta(g+\beta)}-\beta)
>3.1955.
$$

For $K>5$ the kinetic term alone suffices. Finite
preparations are a form core since the potential is
diagonal and the hopping bounded. The inequality
extends to the full operator.

**Individual-link check.** Use the unprojected
electric coordinate instead, with $p=1$. The sum
of the last two terms is $1-P(\text{port}=o)$ by
the measured charge divergence. This gives
$(3-K)/2\le\sqrt{2KU}$ and the independent weaker
bound $36(\sqrt{\beta(g+\beta)}-\beta)>2.9027$
at $\beta=1/96$. Both calculations exclude the two
controlled prices in [the delivery experiment](ENERGY.md).

## Finite upper witness and stability

Set amplitudes to zero outside the ball reached in
seven moves. Retain the full diagonal $5g$ including
all edges out of the ball. A sparse eigenvector selects
a trial vector. Multiplying by $10^7$ and rounding
gives integer amplitudes $z$. With directed adjacency
$A$ on the retained reports, the variational bound
using $\pi<22/7$ is

$$
\frac{66(5z^tz-z^tAz)+7\sum_s z_s^2\|n_s\|^2}{14z^tz}.
$$

All terms are checked with integer arithmetic. Both
mouths give 24,128 reports at depth seven and a bound
below 7.04. The replay gives
$4926774524293865/699999959173529$. Rounded trial
vectors may vary across solvers. No accuracy assumption
on the eigensolver enters the bound.

| Depth | Reports | Floating trial work | Electric contribution |
|---:|---:|---:|---:|
| 2 | 26 | 9.88828 | .45481 |
| 4 | 426 | 7.76485 | .84095 |
| 6 | 6,461 | 7.17403 | 1.17885 |
| 7 | 24,128 | 7.03595 | 1.33299 |

There are finitely many integer fields below each
fixed price. The diagonal resolvent is compact by
finite truncation. Bounded hopping preserves compact
resolvent by the resolvent identity. The lowest level
is an eigenvalue. Taking absolute values cannot raise
the energy, and the eigenvalue equation propagates
strict positivity on this connected graph. Equality
in the edge inequalities forces a common phase,
hence the lowest eigenspace is simple.

This is a stable level of a confined charge. For
any finite-energy release under this fixed generator,
[the field inequality](VOLUME.md) gives
$\langle |X|^2+|Y|^2\rangle\le20$ times the conserved
mean work at every stop. The same charge cannot
propagate arbitrarily far with a fixed positive
detection probability on these pointers. This
exclusion applies to the blank single-cell preparation
and the specified current readers. It imposes no
such constraint on the [seven-receiver coordinates](../../holography/README.md)
without a proved correspondence.

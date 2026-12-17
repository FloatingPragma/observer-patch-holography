# Which angular measurements can the six homes make?

**2a · Finite apparatus, arbitrarily accurate settings.** On the
[registered path](sky.py) D B A C H J of Level 202 fork 204, the exterior
team can approximate every two-outcome projective measurement on AC using
AC H J. The receiving team can do the same on DB A C after the fixed
transfer. The initial BD alternative stays outside either four-home
detector and supplies its blank. No measurement result is discarded by
the analyzer. Four sites are minimal for this class of measurements.

Use the [same matched preparation and enrolled contacts](../echoport/README.md).
The resources are one neutral single, vacancies, phase-preserving switching
of isolated visits, chosen finite words and a final position read grouped
into two bins. These are prepared follow-ups. No continuously adjustable
angle, intermediate path record or proper duration is assumed.

## Why the available turns suffice

Remove the common electric phase, including that of HJ. A visit on link
$j$ acts by $T_j=I-(1+i)P_j$, with $P_j$ the projector on
$(e_j-e_{j+1})/\sqrt2$. It fixes the uniform vector, has eigenvalue $-i$
on that difference and has inverse $T_j^3$. Call the sum-zero subspace
the dark space.

On three successive seats let $W=T_0 T_1^\dagger$. Its dark determinant
is one. Since $\operatorname{tr}(P_0P_1)=1/4$, its dark trace is
$2-2+2/4=1/2$. Its eigenvalues are $e^{\pm i\theta}$ with
$\cos\theta=1/4$. The angle divided by $\pi$ is irrational. Otherwise
the trace would be a rational algebraic integer, hence integral. Powers
therefore fill a circle in closure.

Conjugate this circle by $T_0$. In the dark basis diagonalizing $P_0$,
$W$ has nonzero off-diagonal entry because the two difference vectors
are neither orthogonal nor parallel. Conjugation multiplies that entry
by $-i$, whereas $W$ and $W^\dagger$ give opposite entries. Thus the
circle axes differ. The traceless skew-Hermitian generator $W-W^\dagger$,
its conjugate and their commutator span $\mathfrak{su}(2)$. Products
approximate sums and brackets by the exponential product and commutator
limits. The closure contains the full dark $SU(2)$.

On four seats the two triple spaces intersect in the line spanned by
$l=(0,1,-1,0)$. Their other directions can be taken as
$(2,-1,-1,0)$ and $(0,-1,-1,2)$. These span the orthogonal complement
of $l$ within the dark space. Each triple supplies both skew-Hermitian
couplings between $l$ and its other direction. Linear combinations give
both couplings to either vector of an orthonormal complementary basis.
Brackets supply the remaining pair and two independent diagonals.
This gives all eight generators of dark $SU(3)$.

## From turns to an arbitrary analyzer

For any orthonormal eigenvectors $v_+,v_-$ on AC let $s_\pm$ be their
component sums. For a sum $s$ with $|s|\le\sqrt2$ use the normalized pair
$$
 b(s)=\tfrac12(s+\sqrt{2-|s|^2},\,s-\sqrt{2-|s|^2}).
$$
Map the two vectors to $b(s_+)$ on the first two seats and $b(s_-)$ on
the last two. Their Gram matrix together with the uniform vector is
unchanged. The resulting isometry fixing that vector has a free fourth
direction whose phase sets determinant one. Approximate this unitary by
the turns above and group the positions by pair. Operator error $\delta$
gives probability error at most $2\delta$ uniformly on inputs. Enumeration
of finite words until the error test passes terminates for each positive
tolerance. This argument supplies no efficient length bound.

**Three-seat control.** One outcome must have a single position. A unit
input with sum $s$ has probability there at most
$$
 \left(|s|/3+\sqrt{(1-|s|^2/3)\,2/3}\right)^2
$$
by its fixed uniform and movable dark projections. The two X eigenvectors
give bounds $8/9$ and $2/3$. Thus one eigenstate has error at least $1/9$,
even in closure. This bound is sharp by aligning the symmetric input's
dark component with the singleton's dark projection. The antisymmetric
input then misses that seat. Two seats have only the one turn axis.
The minimum concerns a single unmarked word and deterministic position
bins. Repeated measurements on separate copies have other capabilities.

## Preparation, filters and finite resolution

A sharp launch cannot prepare every two-rail direction by a deterministic
unmarked word. Unit total amplitude in modulus and no leakage would force
the real cross term between the two rails to vanish. For a **known** target
$v$ choose its phase to make its sum $s$ real and nonnegative. The four-seat
vector
$$
 2^{-1/2}\big(v,b(\sqrt2-s)\big)
$$
is normalized with sum one. Dark $SU(3)$ can carry a sharp launch to it
in closure because the dark norms agree. A sharp check of **empty helpers**
heralds $v$ with probability approaching $1/2$. This bound is optimal
uniformly for one such attempt. A target of sum zero leaves the helpers
to carry the full sum one and thus at least half the norm squared.
Keep failures and count retries before sending the prepared signal.

There is also a gate construction in [the pulse checks](sky.py).
The CH, HJ, CH-inverse loop with helpers checked empty gives
$\operatorname{diag}(1,z)$ on AC, $z=(3-i)/4$. Its reversed conjugate
by the AC swap, checked again, gives $\operatorname{diag}(\bar z,1)$.
Together the success probability is $5/8$ independently of the input,
with phase ratio $(4-3i)/5$. Its powers are dense on the circle by the
same rational-trace test, now with trace $8/5$. A single AC turn rotates
around X by a quarter turn up to sign. Conjugating the phase circle
therefore supplies a perpendicular axis and both generate every qubit
rotation up to phase. Success for $k$ such phase pairs is $(5/8)^k$.
Omitting the first check adds an off-diagonal amplitude $3/8$.
The dark-space analyzer requires neither of these heralds.

For the [three-seat echo](../echoport/README.md), let $p_-$ be the
antisymmetric probability of the first two seats after the forward word.
The signed reading is $r=1-2p_-$. A sharp launch has dark norm squared
$2/3$. Dark $SU(2)$ rotates that vector to any orientation, so $p_-$ is
dense on $[0,2/3]$ and $r$ on $[-1/3,1]$. Positive radii cover $[0,1]$
in closure. At finite length the amplitudes are Gaussian dyadics up to
common phase. Exact $3/5$ cannot occur in this unmarked calibration.

| Maximum forward visits | Distinct nonnegative radii | Largest consecutive gap |
|---:|---:|---:|
| 4 | 5 | 1/2 |
| 8 | 14 | 3/16 |
| 12 | 73 | 13/256 |

Both endpoints occur. Twelve visits therefore give a radius within
$13/512$ of any specified target, before statistical error. In the
two-triple echo a word of length $n$ costs $8n+4$ single-link visits
before the fixed permutation, counting both triples.

**2b · Scope.** These directions label distinguishable measurement settings.
Their identification with transverse proper lengths or directions in a
shared spacetime requires the separate geometric comparison. This closure
is a limit of finite protocols on the same homes, with no spatial refinement
or universal clock inferred.

[Independent checks](test_directions.py) verify the two Lie spans,
four-seat completion, three-seat bound, phase control and finite net.
From the RER root run

~~~sh
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/sky/test_directions.py
~~~

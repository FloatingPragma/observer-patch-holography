# Can the hand carry another conserved energy?

In [Duet](../SPEC.md) two neighbours can move half a unit of reserve
and compare their load and edge readings. A question also changes the
hands they carry. Could the hands supply another conserved term,
perhaps one that balances only after averaging the detector answers?

For additive quantum readings conserved in mean **at every offered
setting** across all openings, the reserve unit fixes the energy up
to constants and signed opening loads. If each opening contains at
most one kind of sign, three more terms survive across both kinds. This result
uses the complete 20-home Duet graph and the specified preparations.
The final law remains open.

## 1 · Substrate

### What is held fixed

Write $s_i=a_i-1$ for the deviation of load $a_i$ from one. The column
of the incidence matrix $D$ for edge $i<j$ has $+1$ at $i$ and $-1$ at
$j$. Let $e$ collect the signed edge readings. Two quantities survive
every comparison in the [law](../candidate.py),

$$
 E=\sum_i(Q_i+s_i^2)+\sum_h e_h^2,\qquad b=s-De .
$$

Indeed a load gain at the lower end increments that edge by the same
amount. The two homes pay for changes in load and edge costs. A face
changes $e$ by a cycle and credits the released edge cost. A reserve
transfer only moves work. A wait leaves the entire ledger fixed.

Allow every opening with blank edges, legal loads, half-unit reserves
$Q_i\ge3$ and arbitrary pure product hands. Include every finite
continuation of positive probability. Use the native receiving detectors,
with no extra meter. The strict comparison can entangle the hands,
then the two sharp readings leave product hands on each resolved
branch. The other comparisons preserve products directly. Use exact
probabilities throughout. A statement for every such opening is a
stronger requirement than conservation on the default release alone.

### Invariance on each branch

**Claim.** Any real function of the current ledger and hand rays,
continuous in the rays at blank ledgers and unchanged on every positive
branch, is a function of $(E,b)$ on this domain. The function has no
journal, controller or tick argument.

At a blank opening, ask each edge once with both homes waiting. Repeat
this sweep. Every finite word has positive probability. Each home
applies its diagonal wait filter three times per sweep. Its entries
$\sqrt{1-\exp((g-Q_i)/16)}$ have a unique maximum at score $g=0$.
With a nonzero ground component at every home, all rays approach the
ground ray. Continuity and invariance give the value at the ground
opening. Such inputs are dense, so this value holds for every hand
preparation. This uses only finite words and their limit.

Next, move half units above the floor along paths of the connected
graph. Each step has positive probability and leaves the edges blank.
All allocations with the same total reserve and loads have equal value.
Trace any reachable configuration to an opening. There the deviations
are $b$ and total reserve is $E-\sum_i b_i^2$, which proves the claim.

### Invariance in mean

**Claim.** Let $\rho_i$ be the ray projector at the start of a question.
Consider any Hermitian five-by-five tables $A_i$ and real edge functions
$f_h$ with $f_h(0)=0$, absorbing constants into the home terms. Suppose

$$
 F=\sum_i\operatorname{tr}(A_i(a_i,Q_i)\rho_i)+\sum_h f_h(e_h)
$$

has the same conditional mean after the question as before, given the
input and the specific offer, including its setting. Sum all readiness,
work and phase outcomes with their actual probabilities. Then

$$
 F=C+cE+\sum_i d_i b_i .
$$

Conversely every such combination is conserved on each branch. The
first claim allows nonlinear functions. This second claim allows changes
on individual branches at the outset and restricts the form of the
reading. Neither claim gives a hand ray to an observer.

**1. Offer from an empty reserve.** At a blank opening let a neighbour
at the floor offer half a unit to the home under test. Even joint
readiness leaves the ledger fixed. The mean action on either local
table is $A\mapsto R^\dagger A R+W^\dagger A W$ for the diagonal ready
and wait filters. The sum of the two changes has zero expectation on
every product input. Varying one ray at a time forces each change to be
scalar. Its diagonal is zero, so it vanishes. This tests each home at
every load and price.

Between unequal scores the multiplier of a matrix entry is the inner
product of two unit vectors of ready and wait amplitudes. Their ready
probabilities differ, so its modulus is less than one. Thus $A$ has
no entries between different scores and commutes with both filters.

**2. Turn at equal loads.** Offer a load question with the same load
at both ends. Only joint readiness adds anything to the filtering.
It applies opposed turns $U,V$ with no detector. The expectation of

$$
 (U^\dagger A_i U-A_i)\otimes I
 + I\otimes(V^\dagger A_j V-A_j)
$$

vanishes on all product rays since both ready filters are invertible.
Each local change is scalar by independent variation and zero by its
trace. Each table therefore commutes with all incident turns.

Every home sees ports 0, 1 and 5. At angle $\pi/6$ each turn has
distinct phases on its two rank-one [port projectors](../../chime/ports.py)
and their joint complement. Within each block the three port lines
are distinct and pairwise nonorthogonal. Their squared overlaps are
$(1+n\cdot n')^2/4$ on the triplet and $(1+m\cdot m')/2$ on the
doublet, with no equal or antipodal directions among those ports.

Two doublet lines span their block. The three triplet lines also span
theirs. Each is circular in its transverse plane, so $x^T x=0$ on
that line. A complex plane in three dimensions contains at most two
such distinct lines. Otherwise the restricted quadratic vanishes
identically and the plane lies in its one-dimensional bilinear
orthogonal complement. Since nonorthogonal eigenvectors of a Hermitian
operator have the same eigenvalue, $A_i$ is scalar on each of the
triplet and doublet blocks.

**3. Move reserve.** Use inputs each in a definite block. A funded
reserve transfer preserves the blocks and all other outcomes leave
the reading unchanged. Joint readiness has positive probability.
The donor's half-step increment thus equals the receiver's, independently
of either load, reserve or block. Connectivity gives a common linear
term $cQ_i$ plus a function of home, load and block.

**4. Compare the receiving detectors.** Filtering alone preserves the
mean. Subtract that mean to compare the joint-ready continuations.
At home $i$ prepare a double load with a doublet hand and at $j$ a
single with a triplet hand. Give both reserve 4.5. Select the transfer
of the double. The single arriving at $i$ carries the hand from $j$.

Choose two preparations at $j$ by inverting its turn and ready filter.
Immediately before detection the single has coordinate ray 0 or 1
in the score basis. The work filter preserves each ray. For ray 0
the sharp phase answer is 0 or 3, each leaving half the weight in
the doublet. For ray 1 the outgoing doublet weight is zero. All other
terms agree, including the block of the moving double. The two single
coefficients must agree at $i$. Each home admits this test.

In a funded strict repair of opposite deviations both outputs are
singles. Hold one input fixed and vary the other between the triplet
and doublet. The output value is independent of both blocks. The
input coefficients therefore agree for loads 0 and 2 as well.

**5. Fix the edge terms.** Subtract the single constants and denote
the remaining load terms for deviations $+1,-1$ by $u_i,v_i$.
On a blank edge $i<j$, a double moving from $i$ to $j$ and a vacancy
moving from $j$ to $i$ both write $-1$ and cost one unit in total.
All non-actions preserve these scalar readings. Hence

$$
 f_{ij}(-1)=c+u_i-u_j=c+v_j-v_i .
$$

The strict input $(+1,-1)$ writes the same edge value and credits
one unit, so $u_i+v_j=c+f_{ij}(-1)$. Thus $u_i+v_i=2c$ throughout
the graph. Set $d_i=u_i-c$. Reversing the motion gives
$f_{ij}(+1)=c-d_i+d_j$. These terms agree with the claimed formula.

After subtracting that conserved combination only edge functions
vanishing at $0,\pm1$ remain. Choose a pentagon containing the edge.
Move one double among singles around it in either direction, without
face offers. For any finite number of laps sufficiently large opening
reserves fund all steps. Each prescribed transfer has positive
probability. At lap $k$ a crossing takes the magnitude from $k-1$ to
$k$. Only the crossing changes that edge and every failure leaves the
edge sum fixed. Mean conservation at that offer therefore equates the
two successive values. Every edge belongs to a pentagon. This proves
the formula for both signs at all reachable magnitudes.

### What changes when signs can only travel?

Consider the union of two families of openings. One allows any number
of doubles among singles. The other allows any number of vacancies
among singles. Keep the same tables for both families and retain all
later comparisons. Like signs can move indefinitely without a strict
repair. This includes the preparations in the [two-return
comparison](../openwave/COPY_WORK.md).

**Claim.** For this restricted domain the complete answer for the
additive mean has three more independent terms,

$$
 k\sum_i s_i^2 + h_+ H_+ + h_- H_- ,
 \qquad H_\pm=\sum_{i:s_i=\pm1}\operatorname{tr}(P_D\rho_i),
$$

where $P_D$ projects onto the doublet. These count the number of signs
and sum the doublet weights separately on each kind of sign.
Independence here is across the stated openings. On one fixed release
the number of signs is fixed.

The empty offer and quiet turn tests use only like signs or singles.
For the reserve step, compare any donor to a single and any receiver
to a single. This gives the same common slope without opposite signs.
The two single probes also apply. Write the residual difference
between doublet and triplet coefficients on a sign at $i$ as
$\delta_i^\pm$. Compare its odd transfer into a single, once with
a pure doublet on the sign and once with a pure triplet. Conditional
on joint readiness the whole sign hand goes to $j$ in its input
block. The receiving single has a block-independent value. Subtracting
the two balance equations gives $\delta_i^\pm=\delta_j^\pm$.
Thus there is one coefficient $h_\pm$ per kind of sign.

Conversely, while signs persist, the filters commute with $P_D$ and
their squared amplitudes sum to one. The turns and link preserve its
range. The exchange carries that range with the sign, and the sharp
detector reads the other hand. Hence each $H_\pm$ is conserved in
mean. A single readiness result can change a mixed hand's weight.
The [travelling label test](../openwave/PHASE_LIMIT.md) distinguishes
the two pure blocks with bounded error using recorded prices and
clock answers.

After subtracting these terms, step 5 gives $u_i+v_i$ common to all
homes. Its value need not be $2c$. Write it as $2(c+k)$ and take
$d_i=u_i-c-k$. The same pentagon argument fixes the edges. This proves
exhaustion. To see independence, varying either carried block fixes
its coefficient and adding the two opposite single-sign increments
removes the signed offsets and fixes $k$ once the work unit is fixed.

With strict comparisons restored, joint readiness removes both
carried weights and two signs. Varying the two hand blocks independently
forces $h_+=h_-=0$, then the strict ledger equation forces $k=0$.
This is why a conserved label in the travelling experiment alone
cannot fix an additional universal energy.

Locality of the sum matters too. For example, multiply $H_+$ by the
indicator that every entry of $b$ is nonnegative. This indicator is
itself conserved. Where it is one, no vacancy can appear. Where it
is zero, the product stays zero. This gives a hand-dependent conserved
mean on the full domain using a test of the whole opening.

### Which zero do identical homes share?

In the [two-return experiment](../openwave/COPY_WORK.md) the trail
accounts for the change in reserve. The full-domain theorem
also limits the ambiguity **between** openings. Suppose a single
extra load on a blank ledger at equal reserves has the same assigned
increment at every address. Then all $d_i$ agree. Since each incidence
column sums to zero, the ambiguity reduces to a common multiple of
total signed excess $S=\sum_i s_i$, plus a constant. In particular
a shift proportional to $S^2(S^2-1)$ agrees at zero and one sign and
fails additivity at two like signs. If opposite load increments also
have equal assigned value, that last linear freedom vanishes and each
increment is $c$. These are extra conventions. Work differences inside
one conserved sector do not establish them.

## 2a · Observer measurements and effective quantum fields

Run `python -m model.candidate_laws.duet.quantum.conservation`
from the repository root. This [calculation](conservation.py) uses the
actual comparison instrument on supplied openings. It checks the port
spans, the two phase probes in all 60 directions and five laps in both
directions. The double pays $5k^2$ half units in $k$ laps. Opening
with 131 half units per home reaches the floor after five laps.
With 128 the last crossing fails.

An independent integer check of the scalar step uses reserves 3 through
5 at half-unit spacing and edges $0,\pm1$. There are 300 home entries
and 60 nonblank edge entries. The 4,500 positive comparisons comprise
4,320 transfers of reserve, 120 odd moves and 60 strict repairs.
Their difference matrix has rank at least 319 modulo 101 and 1009.
The 41 independent columns for site constants, signed offsets and
energy vanish under this matrix over the integers, giving the reverse
bound on rational rank. Keeping only the 3,480 comparisons on openings
without opposite signs gives rank 318. The extra scalar direction
counts non-single loads. A strict repair breaks it.

The [two-hand operators](instrument.py) check the block terms
separately. On each edge take either sign at the lower end and a
single or an opposite sign at the upper end, at prices 4.5 and 5.
For both settings sum every branch including waits, for 240 offers.
The predicted loss of carried doublet weight on the lower sign is
zero against a single and exactly its joint-ready weight against the
opposite sign. The calculation checks the whole two-hand operator
with absolute tolerance $2\times10^{-12}$. The finite checks test
bounded tables and particular prices. The proof covers all prices.

## 2b · Emergent consensus universe

Observers who match reserve transfers can fix the work unit. The
opening offsets remain free. The argument allows energies of interacting
sets of homes, readings that depend on history, a different detector
and conservation only after averaging a particular lottery of settings.
It leaves open how motion or binding draws on the existing budget.
A physical energy comparison needs an independent clock and a measured
response of the same preparation to a change in motion.

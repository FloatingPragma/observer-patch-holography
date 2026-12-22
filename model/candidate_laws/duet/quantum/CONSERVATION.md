# Can the hand carry another conserved energy?

In [Duet](../SPEC.md) two neighbours can move half a unit of reserve
and compare their load and edge readings. A question also changes the
hands they carry. Could the hands supply another conserved term,
perhaps one that balances only after averaging the detector answers?

For additive quantum readings conserved in mean **under the native
random offers**, the reserve unit fixes the energy up to constants
and signed opening loads. If each opening contains at most one kind
of sign, three more terms survive across both kinds. The result uses
the complete 20-home Duet graph and the specified preparations.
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
input. Average over the full proposal lottery and all readiness,
work and phase answers with their actual probabilities. Require this
at every reachable input. Then

$$
 F=C+cE+\sum_i d_i b_i .
$$

Conversely every such combination is conserved on each branch. The
first claim allows nonlinear functions. This second claim allows changes
on individual branches at the outset and restricts the form of the
reading. Neither claim gives a hand ray to an observer.

**1. Use uniform loads to constrain the hands.** Take a blank ledger
with the same load at every home. The charges and edges stay fixed.
Choose the total reserve and restrict each hand to a specified block,
triplet or doublet. All branches preserve these restrictions. There
are finitely many reserve allocations and a compact product of rays.
Thus $F$ has a maximum. Since its mean is unchanged and every offer
has positive probability, each possible answer at a maximum attains
that same maximum.

At a maximizing allocation the maximizing rays are the product of
the top eigenspaces of the compressed local tables. A wait at both
ends of an edge preserves that product. Each local top space is
therefore invariant under its wait filter $W$. The diagonal entries
of $W$ distinguish the scores, so the ready filter $R$, a function
of $W$, maps the space onto itself. Joint readiness on the same
load question gives the quiet turn times $R$. Hence every incident
turn preserves the top space.

Every home sees ports 0, 1 and 5. At angle $\pi/6$ each turn has
distinct phases on its two rank-one [port projectors](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py)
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
operator have the same eigenvalue, any commuting Hermitian matrix is
scalar on each block. An invariant subspace of
unitary turns reduces them in finite dimension. Its projector commutes
with the turns, so within either block the top space must be the whole
block. This proves scalar compression at that allocation.

Funded reserve transfers reach every allocation of the same total
while preserving maximality. Thus for each list of blocks the value
is constant over all such allocations. Varying the total covers every
price. Comparing a half-unit transfer with arbitrary endpoint prices
and blocks gives a common slope $c_a$ for each uniform load $a$.

The block-diagonal part by itself preserves the mean on these uniform
openings. The reserve sum is fixed, and each home preserves its mean
block weights under the complete filters and quiet turns. Subtract
this part and maximize the remaining sum of cross terms on unrestricted
product rays at fixed total reserve. The same wait and turn argument
applies. Each top space contains a pure block ray, since its projector
is scalar on each block. Hence the maximum is zero. Applying the same
argument to the negative gives minimum zero. Varying one ray at a time
eliminates every cross term. The tables depend only on the local load
and price, so this reduction holds also at mixed loads.

**2. Isolate an odd move in the lottery.** Use only singles and one
kind of sign on a blank ledger. Choose definite blocks at all homes
and prices strictly above the floor. All odd moves are funded. The two
reserve directions cancel in mean since their probabilities agree and
the table slopes are constant at each load. Faces are stable. Holds,
waits and quiet comparisons preserve the block labels.

For a sign at $i$ and a single at $j$, the contribution of the moving
choice to the mean change therefore has the form

$$
 K_{ij}\, z_i z_j,\qquad z_i=\exp(-Q_i/16).
$$

Indeed each ready probability is $z_i$ times a positive factor fixed
by the input ray. On readiness the price cancels from the normalized
ray up to overall phase. The prices travel with the loads and each
pays half a unit. Thus the change conditional on moving, averaged over
the receiving detectors, is independent of the two prices even if the
slopes differ.

The total drift vanishes for all those prices. Take the difference
between two prices at $i$, then between two at $j$. Only their
common edge contributes to both differences. Its coefficient is
therefore zero. This proves balance conditional on that move. It also
applies to a funded move in a ledger with some other prices at the
floor, since only the two local inputs enter its change.

**3. Compare the slopes.** Put one sign at the floor and all singles
above it. Moves out of the sign are blocked. Only incoming reserve
transfers at that home can change the mean. Every such transfer has
the same increment $(c_a-c_1)/2$ and has positive probability.
Thus $c_a=c_1$ for both kinds of sign. Write $c$ for the common slope.

**4. Compare the receiving detectors.** Use the odd move isolated
in step 2. At home $i$ prepare a double load with a doublet hand and at $j$ a
single with a triplet hand. Give both reserve 4.5. Select the transfer
of the double. The single arriving at $i$ carries the hand from $j$.

Choose two preparations at $j$ by inverting its turn and ready filter.
Immediately before detection the single has coordinate ray 0 or 1
in the score basis. The work filter preserves each ray. For ray 0
the sharp phase answer is 0 or 3, each leaving half the weight in
the doublet. For ray 1 the outgoing doublet weight is zero. All other
terms agree, including the block of the moving double. The two single
coefficients must agree at $i$. Each home admits this test.

Allow both signs. In a strict repair both outputs are singles. With
the common slope and block-independent singles, the conditional change
is independent of the prices and of the two proposed orientations.
At prices above the floor, the same two-price difference isolates
the strict edge. Its conditional change must also vanish.
Hold one input fixed and vary the other between the triplet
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
$k$.

There is one more point for the lottery. Fix any finite prefix of
this walk with all participants ready and fixed positive detector
answers. At sufficiently high opening prices the same prefix works
for every independent increase of those prices. The hands at its end
are independent of these increases as rays. The prices at its end
are a permutation of the opening prices plus fixed shifts. All next
moves can be funded.

The remaining edge sum changes only on joint action. Its mean drift
is a polynomial of degree at most one in each $z_i$ separately.
Each active edge contributes a pair monomial and each face a
five-home monomial. Independent variation between two high prices
at each home forces every coefficient to vanish by interpolation.
On the edge about to be crossed there is only one moving choice.
It has positive weight. Its change must vanish, even when a face
release can change the same edge. Thus each successive edge value
agrees with its predecessor. Every edge belongs to a pentagon and
the two directions give both signs.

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

Steps 1 through 3 and the single probes use at most one kind of sign.
Write the residual difference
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

**Check the lottery separately.** Use the fourth power of the 0–1
edge reading as a deliberately false invariant. Follow three positive
laps of the pentagon with all opening reserves at 32. The next
0-to-1 move takes the magnitude from three to four. Both incident
faces can also change the edge. For each of 16 preparations raise
a subset of four opening prices by 16, tracing each price through
the exchanges. The four final prices varied are the two endpoints
and one other participant unique to each of the two faces.

Sum all 180 offers, with every non-action contributing zero.
Raising a price multiplies its variable by $r=\exp(-1)$. For the
two endpoint variables, take the difference of the low and high
drifts divided by $1-r$. This gives 0.25731352 with the other
prices low. For each remaining variable take the high value minus
$r$ times the low, divided by $1-r$. This removes both face terms.
The isolated edge contribution is 0.26038675. It agrees within
$2\times10^{-12}$ with the moving offer probability times joint
readiness times $4^4-3^4$.

## 2b · Emergent consensus universe

Observers who match reserve transfers can fix the work unit. The
opening offsets remain free. The argument leaves open energies of interacting
sets of homes, readings that depend on history, a different detector
and conservation required only on a particular starting ensemble.
It leaves open how motion or binding draws on the existing budget.
A physical energy comparison needs an independent clock and a measured
response of the same preparation to a change in motion.

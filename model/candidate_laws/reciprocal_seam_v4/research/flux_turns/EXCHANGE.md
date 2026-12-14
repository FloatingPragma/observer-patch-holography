# Why do two crossings change the sign?

## What the contact does

Use the [v4 tree](../../dynamics.py) with its fixed exterior, integer
currents, enrolled edges and local priority order. Enrol one to
three edges at each holder. Keep idle enrolled edges in the order.
The [address book](../charged_words/words.py) implements the signed
chart group by permutations. Write Z for the central turn. The
half turns a, b and ab obey a² = b² = Z and ab = Zba. These
relations concern permutations on both lifts. Z has opposite
readings on the two central parities.

At a holder assign the first available slots of (1,a,b). For
outgoing readings f define F(f) as the product of the slot actions
raised to f in slot order. If crossing e changes its outward reading
by δ, compare appending that action with registering the result
in order. The [command](turns.py) is

    D = F(f + δ e)⁻¹ F(f) hₑ^δ.

Apply the two endpoint commands to the travelling address, using
the opposite change at the peer. Keep each change coherent and
leave no separate record of which order occurred. The signed
electric updates themselves are the usual reciprocal copies.
The ability to execute this controlled permutation, keep the same
internal address during transfer and close its auxiliary records
is a design choice. The reduced model represents each local
address copy by its index. It supplies the transfer between copies
and omits the physical cost of the address apparatus.

Moving the appended factor past later slots gives one Z for each
anticommuting pair raised to an odd product of exponents. Thus
only the middle slot at a trivalent holder can contribute, and it
gives Z raised to δ times the last reading. Reversing the move
gives the same central element. Edges with disjoint endpoints
can read a common idle link. Neither writes that link, so their
actions commute. A change by an even number gives the identity.
On paths even the middle and last slot pair is absent.

The spin transport statement concerns vacancies and identical
lowers, at most one per holder. Leave two occupied seats untouched
on contact and carry the address across a vacancy in either direction.
On aligned central eigeninputs the result is a signed whole swap T.
It is a self-adjoint involution. In a layer use

    V = Σ fₑ²/108,      H = V + g Σ_active (I − Tₑ).

All enrolled edges pay their field price once. The exponential
uses the matched v4 interval. For other stocks the code compares
a scalar rule with the same central factor on changes of odd
parity. The exchange proof here makes no spin assignment for
these other stocks.

## A closed comparison

A and B use two separate [strict openings](junction.py). All 16
collar and orientation combinations give the same sharp load
after routing. H and C are vacant. Spoke currents start at zero.
Name a whole H contact by its outer holder. Compare ACBACB with
ACBBCA. The former exchanges the two inputs and the latter
retraces its path. Both close the loads and all the field readings.
The sums of squared spoke currents after each move are

    9, 18, 27, 18, 9, 0.

The common phase cancels. In the first arm only the first B move
sees an odd C reading. In the second arm the two B contributions
cancel. On odd inputs the relative map on the ordered spin slots is
minus the transposition. For normalized inputs u,v the difference
port probability is (1 + |⟨u,v⟩|²)/2. With the turns idle the plus
becomes minus. Keeping a distinct copy of either interior history
kills the overlap. This uses commanded whole transfers. Under the
scheduled release the [second calculation](junction.py) uses the
exact one-edge amplitudes of the ordinary contact, applying literal
permutations of both 120-element arrays on off-diagonal moves. Each
two-seat block has the same diagonal prices and the reverse
permutation is its inverse. Expanding powers of that block proves
the prescription for its exponential.

Among the 64 ordered triples of idle and the three half turns, a
single active axis always commutes with the other slots. With two
active slots only distinct axes work, giving 18 choices. With three
active slots only the six permutations of all axes work. In the
latter case all three pairs anticommute. With two equal axes there
are zero or two such pairs. The [census](occupation.py) checks this
bound on controls in this family by the difference port and a
separate test of every transition. It gives no minimum over other
address rules.

## Every closed history on a tree

For any finite tree of this class, any filling by identical odd
lowers and any initial integer fluxes, transport around a closed
occupation history acts by the permutation of the input addresses
times its parity sign. Ignore waits and contacts with equal loads.
Here is the argument.

1. For the proof first use (a,b,ab) so every pair anticommutes.
   Each edge separates the tree. Restoring the occupied subset
   requires the same number of crossings in each direction across
   each cut. Initial spectator readings therefore contribute an
   even total exponent. Each hop changes its own edge by an odd
   number. Counting later slots in D counts one inversion for
   each earlier crossing of a later incident edge. Thus the sign
   is the parity of the inversions between distinct incident edges.
2. Independently order the holders and toggle occupation at i
   with a factor (−1) raised to the number occupied before i.
   Call this bookkeeping operator γᵢ. It squares to one. Distinct
   toggles anticommute since exactly one changes the other's count.
   A legal hop from i to j is represented by γⱼγᵢ. Its sign counts
   the occupied positions strictly between the two seats. This is
   precisely the parity of reordering the transported label among
   the others. The product on a closed walk gives the permutation
   sign. These operators enter only this proof.
3. Two oriented hop operators anticommute exactly when their edges
   are distinct and incident. Reverse hops are inverses. Sort the
   history by the common edge priority, preserving the order within
   each edge. Each edge block cancels by the balanced cut count.
   The sorting sign equals the inversion sign from step 1. One may
   sort the chronological list with the first move acting on the
   right throughout.
4. Suppressing the first axis drops just the inversions involving
   that slot. At each holder the nontrivial visits alternate
   between arrival and departure. There are 2r visits via the first
   slot, r in each direction. Their positions in the local list
   therefore include r odd and r even numbers. Bringing them to
   the first 2r positions takes an even number of transpositions,
   since both position sums have parity r. The [Lean proof](Reading.lean)
   counts these transpositions in consecutive visit pairs.
   The same argument applies when a holder has fewer slots.

As a result a phase per occupied subset relates the aligned
transition matrices to ordered alternating hops. Define it by the
ratio along a path from the launch. The closed-history argument
makes this independent of the path. The [receiver check](occupation.py)
solves these phases from all edges and checks consistency on 27
unlabelled subcubic trees with two through eight holders, every
filling count, both rules and a mixed signed electric seed. It checks
51,944 steps on 7,896 inputs. The proof covers other seeds too.

The diagonal price on a bond counts one occupied end. In occupation
notation it is g(nᵢ+nⱼ−2nᵢnⱼ). The last term matters for adjacent
charges. Exchange parity alone does not give free propagation, a
continuum spin-statistics theorem or indistinguishability of all
doublet preparations. The proof uses a tree to balance counts.
A closed walk on a cycle can leave a circulation.

## Can one charged input predict three arrivals?

The [prediction](prediction.py) compares a direct transfer with a
transfer carrying the turn command. Use one odd input on each of
the three slots with the other two readings independently 0 or 3.
Only slot two with an odd third reading changes the sign. Recover
the sign from the sum port. Extension to other readings uses the
proved parity dependence. The apparatus supplies the edge order,
v4 contact rates and electric price rule.

Freeze these twelve signs and combine ordinary local two-seat
matrices. Remove the terminal link phase from each active matrix,
then charge the complete terminal field once per layer. Different
active edges leave one another's fields unchanged. On the second
graph take 03, 01, 02, 34, 35 in order. Occupy 1, 2, 4 and start
with zero internal fields. Hold out counts 6, 12, 24 and 48.
An independent exponential of the full signed layer gives all
80 probabilities to within 3 × 10⁻¹⁵ in the replay. Total variation
from ordinary transport is .09346, .44197, .37797 and .38657.

At 200,000 simulated trials per setting the union of 92 two-sided
Hoeffding bounds at 1% risk has half-width .004955 rounded outward.
The largest held-out discrepancy is .00110 rounded outward. The
sign fit rejects an interval that touches 1/2. An unresolved
calibration, a failed closed comparison or a held-out violation
would invalidate the corresponding inference. Shared model
assumptions limit the reach of this internal forecast.

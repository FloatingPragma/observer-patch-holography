# Which stocks and links does the guide use?

## R offers an ordinary lower

The [repair](../work/rule.py) on a double and a vacancy with field
zero and reserve nine gives both collar alternatives. Each permits
two weak outcomes with equal probability. R accepts its lower
(label 5, charge −3 in thirds) with total probability one half.
The other output is the upper. The outward field at the double
changes to +3 on acceptance and the reserve falls to zero. On
refusal the field stays zero and the reserve stays nine. Three
parked colours can balance the input double.

R offers its lower to the home of A₀. A vacancy accepts it and
the outward field from R increases by three. Otherwise R keeps
it. The complete instrument preserves a flag for either refusal.
R can also split coherently between delivery and storage when
the home starts empty. In that case the final comparison includes
both field and reserve copies. A permanent record of which branch
was taken removes the interference.

## A bounded electric path

The backbone with N receivers runs from R through

    A₀ — X₀ — B₀ — A₁ — X₁ — B₁ — … — A(N−1).

Each A and B has a home on the backbone and a tip. X is an empty
relay. Each X and each B tip has its own side chain of three held
colours with total charge +3. No vertex needs more than three
gateways. Start with both seats at each B full and both at A
empty. There are 2(N−1) ordinary lowers. A hole at B carries the
opposite change in charge.

The outward field from a home to its tip is f+3t at A and
−3−f+3t at B, where t records tip occupation. The exterior charges
at the tip are f and −f respectively, with their opposites at
home. At f = 0 every exterior vanishes. At f = −1 the apparatus
supplies a different boundary. The outward reading after contact
j is 3ν + 6b − 3l. Here ν counts donations, b counts B contacts
through j and l counts all occupied seats through j. Each X beyond
an A increases the reading by three. These rules follow by summing
the endpoint charge balances. There is only one possible flow on
the tree for each word.

For each backbone edge e choose Tₑ = 1 + max Fₑ² over the permitted
inventory sectors before any measurement. The extreme prefix loads
are max(0,K−r) and min(K,s) for K lowers, s seats in the prefix
and r outside it. A coherent reserve holds Tₑ−Fₑ². In particular
the R edge starts with ten for one offer. The additional coupling
requires a positive reserve on each traversed backbone edge at
both ends of a transition. A transfer to the right writes +3
on each of those edges. The local [exchange](../work/rule.py)
and its reverse pay the difference exactly. Only the tips contribute
a variable field price to the release.

A home transfer crosses at most two edges, a tip transfer at most
four including its two tails. A single forward write per edge
suffices to change the records. An occupied intermediate seat sends
before receiving and a vacancy receives before sending. These
precedences orient a path and cannot cycle. Reverse the order to
undo the writes. The [wiring check](wires.py) covers all 15 binary
interior patterns and checks the actual changes for all 32,604
unordered moves in the four-receiver sectors, plus 1,716 admissions.
The backbone accounts total 757 squared field units. The tails,
source, parked colours and controller are separate.

This proves a local description of each transition. The release
supplies its simultaneous generator and its controlled signs.
The intermediate writes above certify endpoint feasibility. A
sequence of ordinary v4 visits would need its own proof of the
coherent amplitudes, timing and transient controller work.

## What propagates?

Write g = π/4 and d = ((f+3)²−f²)/108. Label contacts from zero,
A first. A single lower pays the [ordinary contact](../../dynamics.py)
price above its empty field,

    M = [[g, −g], [−g, g+d]].

A double pays d and an additional 2g flag. At B the tip increment
is −d and the extra flag applies to the empty word instead. The
flag is a local choice with the price of an odd [neutral comparison](../native_pairs/CABLE.md).
Subtract the constant 2g per B. The B single then costs −Z M Z
with Z = diag(1,−1). In both cases the double costs the trace
and the empty word costs zero in this convention.

A bridge between j and j+1 connects matching seats r, home 0
and tip 1. Its amplitude is g times (−1)^(j+r). In the order
home, tip, next home, next tip, multiply by −1 when the intervening
seat is occupied. These are the matrix elements of the exterior
action of the one-body hopping term. A hop through an occupied
seat requires one interchange in the ordered product. Equal
endpoints give no hop. The [stock calculation](words.py) implements
each matrix element on complete words. It uses no complementary
stock type or changing total inventory during free propagation.

Conjugate every B by Z. The diagonal blocks become M and −M.
The bridge matrix is g times the incidence matrix of the open
A chain, acting identically on home and tip. Each column has
a +1 and a neighbouring −1. Its product with its transpose has
the cosine modes cos(πk(i+1/2)/N) with eigenvalues
λₖ = 4 sin²(πk/(2N)). Substitution gives the same equation at
both ends by reflecting the endpoint values. The N distinct
eigenvalues give a basis. For each eigenvalue m of M the uniform
mode stays on A at price m. Each k from 1 to N−1 has block

    [[m, g√λₖ], [g√λₖ, −m]],     Eₖ² = m² + g²λₖ.

There are two unpaired uniform A modes and 2(N−1) negative
modes. This identifies the lower uniform line used by the
[measurements](READINGS.md). A common energy per lower, including
the donor in storage, cancels in every comparison. The displayed
prices use a specified storage reference.

## Where does the comparison with v4 hold?

An isolated A single uses its bare v4 term. With the four held
stocks the five complex transfer and retention amplitudes match
the original service at counts one and two within 10⁻¹⁰. The
[reference panel](ordinary.py) checks 904,320 detector entries
through the equivalent isolated contact. In the loaded guide with
both B seats full, disconnecting the bridges recovers the isolated
A₀ tip probability. Activating them changes it even though the
initial A₀ charge is the same. The simultaneous terms, flags,
reserves, contact choices and orientation signs define a separate
law on these bookings. Ordinary dispatch, unrestricted field
evolution, other preparations and larger spheres lie outside
the comparison.

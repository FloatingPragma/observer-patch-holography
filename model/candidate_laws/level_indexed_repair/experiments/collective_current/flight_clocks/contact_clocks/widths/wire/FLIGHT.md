# Can extra echoes separate flight from handling?

**No, even with reciprocal flights and constant handling at each
station.** On the 38 working stations there are 54 undirected links.
The return clocks leave 37 independent ways to change the travel
times. They also give 17 independent tests of this explanation.
A change confined to any one link would be visible in at least
one test if all other flight times stayed fixed.

This result concerns one model of the [contact intervals](PROOF.md)
in level-indexed repair v0.1. No physical flight speed, optical
distance or final law is assumed established.

## 2a · What the instrument would have to measure

Fix the unit with the [calibration](PROOF.md). Write \(\lambda\)
for half a return. On every directed contact the [checker](flight.py)
finds at least 282 actual chains of three successive matched payments
\(i\to j,\ j\to i,\ i\to j\) in the 160 ordinary runs. Both passages
must be immediate. The first and last payments are consecutive on
their contact. These counts include overlapping chains.

Suppose a trip in either direction takes \(f_{ij}\), and a station i
takes \(b_i\) to answer. Use the same handling time for every
immediate response there. This is a restricted physical interpretation,
stronger than the passage hypothesis. Each pair of passages gives

\[
  2 f_{ij} + b_i + b_j = 2\lambda .
\]

An independent measurement of the **sum** of the two handling times
on that contact would suffice to find its flight time. Separating
the two contributions to that sum is unnecessary.

## 2b · Why the whole record allows this freedom

Choose any \(0<b_i<\lambda\) independently. Put
\(f_{ij}=\lambda-(b_i+b_j)/2\). Here is a consistency witness for
the entire ordinary service, including traffic outside the immediate
chains. For this proof only, index successive half-services by n.
Place an issue from i at \(n\lambda+b_i/2\) and its receipt at j at
\((n+1)\lambda-b_j/2\). The difference is the stated positive
flight time. A next-opportunity reply follows after exactly \(b_j\).
All incoming payments in one intake keep a common date, with the
same processing order. Later payments, masks, copied pages, credits
and reported marks are unchanged. Service indices enter only the
proof of compatible assignments. No observer uses them as clock data.

In particular the issue-to-issue delay is
\(\lambda+(b_j-b_i)/2\), of the required offset form. Dating the
receipts instead also gives that form with different offsets.
No number of additional openings of this kind can distinguish these
assignments by the original journals alone. Holding every handling
time at \(\lambda/4\) gives flight \(3\lambda/4\) throughout.
Increasing only 0's handling time to \(3\lambda/4\) reduces each
incident flight to \(\lambda/2\). The two clocks still agree on every
return, including [the test with the second reader](README.md).

## Which timing changes could survive a handling control?

The map \(b\mapsto (b_i+b_j)_{ij}\) has a one-dimensional kernel.
The graph is connected and bipartite. A zero sum fixes each neighbour
to the opposite value, leaving exactly one free value. Thus the image
has dimension 37. The strict positive examples above realize a
relatively open subset of it. With the return unit fixed, 37 independent
linear scalar measurements of these sums are necessary to recover all
flight times in this class. A spanning tree suffices. Pick a provisional
value at 0 and solve outwards. Changing that value alternates signs
and leaves every edge sum unchanged. The provisional values themselves
need not be physical handling times.

On the other 17 edges compare the proposed sum with the tree prediction.
Equivalently, alternate signs around the even cycle each edge closes.
Every station contributes with both signs. For example, on

\[
 0\to3\to12\to15\to10\to1\to2\to7\to8\to5\to0
\]

the sum of five alternating flight times equals the sum of the other
five. If each independently measured flight has error at most e,
a discrepancy greater than \(10e\) rules out this description.
No independence of the errors is required. The 17 cycle tests are
independent since each uses its own edge outside the tree. The
checker perturbs each of the 54 sums separately. All 54 single-link
changes fail a test. Different station delays cannot conceal one
isolated change.

These tests constrain a proposed separation of flight and handling.
They do not measure those flight times. Nonreciprocal propagation,
handling that varies with the route, or a failure of the original
clock calibration require separate comparisons. Run `python3 -IBS flight.py`
here to check the chains, tree, witnesses and perturbations.

# Which rule can the homes identify?

[Hinge](../README.md) · [Scorecard](../SCORECARD.md) · [Two repairs and the signed check](TRANSFER.md)

**One first reading at each home in a cap distinguishes the two Hinge rules from Level 2 onward.** At Level 1 even the whole screen can give identical first readings under opposite rules. At every refined level two controlled openings suffice to recover every settled sign. These are tests of Hinge and its flat control. The final law remains open.

Identifying the vote a run used and choosing which vote a law needs are different questions. One choice has a sharp cost. If the same signed comparison must survive on either half of a divided link, only the flat control passes. This requirement concerns a specified comparison. OPH can admit other readers.

## 2a · Observer measurements

Each triangular home has three neighbours. It starts with its count $d_h$ of sign writes, then reports the mean $m_t(h)$ of its three integer receipts at each local batch $t$. All comparisons below use the addresses on the [refined screen](../screen.py). The time labels here only order packets. A controller sets the opening and repair tree. The homes share the address correspondence across preparations.

Write $s_{hg}$ for the sign facing from $h$ to neighbour $g$, so $s_{gh}=-s_{hg}$. Put $(Tf)_h=-\sum_g s_{hg} f_g$. At most two edges of the triangle can belong to the repair tree. Thus $3\le d_h\le5$. The [literal wave](../law.py) gives

$$
m_0=d,\qquad m_1=Td,\qquad m_{t+1}=2Tm_t+9m_{t-1}\quad(t\ge1).
$$

For the last equality, sum the three replies. The term sent straight back uses the opposite sign on the reverse journey. The sum of the three words a home sent in the preceding batch, with the outgoing signs removed, is nine times its previous mean. This gives the positive last term.

### One cap tells the votes apart

A first mean is the signed sum of three neighbouring counts. If all three signs agree its magnitude is at least 9. Otherwise it lies between 1 and 7. The outgoing sign product of the home is therefore $-\operatorname{sgn} m_1$ in the first case and $+\operatorname{sgn} m_1$ in the second.

Take the five original faces meeting corner 0. Put all their refined vertices in $C$. Use the homes with at least two vertices in $C$, including the outside triangles on its boundary. Multiply their inferred products. This gives the product of the votes in $C$.

To see why, put $n=2^L$. The boundary has $5n$ sides. In the product of the votes, each home contributes one sign for each starting vertex inside. In the home product, an outside triangle along a boundary side contributes one extra sign starting at its outside vertex. Its edge into the cap faces the omitted reverse sign from the next triangle with just one vertex inside. Each outside neighbour of an original boundary side has only that side on the cap. Subdivision gives one such pair per boundary segment. The reverse directions contribute a total factor $(-1)^{5n}=1$ for $L\ge1$. [The reader](means.py) also checks the pairing of the directed addresses.

There are $1+5n(n+1)/2$ vertices in the cap, counting the centre and the successive rows of $5j$ vertices. Six are fivefold and vote positive. For $L\ge2$ an odd number are sixfold. Their common vote is exactly the product the homes read. This additional check uses one preparation and needs no counts, individual lanes or sign table. The calculation distinguishes the two uniform rules within the declared class.

### Two first readings recover the entire table

In the second opening reverse the sign frame of every central child. This flips every spoke between a centre and an outer child. Each corner sees an even number of flips. The tree therefore performs exactly the same repairs and the counts coincide. The positive initial counts stay fixed, so this is a physical change to the preparation.

1. At each outer child half the second mean minus half the first, both from batch one, gives the outgoing spoke sign times the central count. The remaining two links follow a ring around an old corner. Half the sum has magnitude at most 2 for opposite signs and at least 6 for equal signs.
2. Thus each outer child knows the product of its two ring signs. Choose one sign per ring and propagate around it, reversing direction across each shared link. Every possible answer differs from this provisional table by reversing whole rings.
3. At the midpoint of old side $uv$ the provisional vote is $V x_u x_v$, where $V$ is the common sixfold vote and $x_u,x_v$ are the unknown ring reversals. The product at the three midpoints of any one old triangle gives $V$. At corner 0 the odd ring size and positive target determine $x_0$. Every other reversal follows along an old spanning tree. Check every remaining vote.

The [inverse](means.py) uses only the first averages of the outer children. It assumes true matched preparations. The reserved centre reports and measured counts check the forward predictions. With counts included the signs determine all later words by the actual update. A family with arbitrary midpoint targets could hide a reversal of a whole sixfold ring by changing the adjacent targets.

[Forty pairs](means.json) on Levels 1 through 5 passed the [blind test](MEAN_PLAN.md), including already settled openings with uniform counts. The entries for each rule and level follow the two seeds in plan order, each drawn opening followed by its settled version. All $3{,}928{,}320$ individual words of batches 1 through 6 in the first runs were reconstructed exactly. Only the first means enter the inverse.

### How much one history can hide

The [counterexamples](test_routes.py) give the exact frame masks and seeds. On Level 1, two openings of the same rule with counts 3 differ on 36 links and give identical first means. This happens for each rule. Across opposite rules, 60 links can differ while counts and first means agree. The second means differ at 26 homes in that pair. The two-preparation bound is sharp for the first-mean problem over the refined family.

On the 20-home screen even an unlimited mean history can hide ten links. For the two exhibited openings both sign tables have $T\mathbf{1}=b$ and $Tb=-\mathbf{1}$ with the same $b$. Both start at $3\mathbf{1}$. The recurrence keeps the entire history in this common two-dimensional space. Individual receipts distinguish the tables in the first batch.

## 1 · Substrate

### Which comparison survives subdivision?

Represent each old home by its central child. Two three-link paths between neighbouring representatives go through the outer children at the ends of the old side. Let $P,Q$ be their directed sign products. Reversing three links multiplies a product by minus one. The sixfold vote around the intervening midpoint is $V=-PQ$.

The [route test](PLAN.md) asks for a scalar unchanged when the two paths are exchanged and odd under either endpoint frame reversal. With literal Hinge, $V=+1$, so exchanging the paths has the same effect as reversing both products. The scalar must vanish. With the flat control, $V=-1$, so $P=Q$. Use $z=-P$ for the comparison. Going around an old corner of valence $j$ traverses a spoke and its reverse at each old home. Their factor $(-1)^j$ cancels the $j$ minus signs in $z$. This preserves the old vote. A pentagon fixes the uniform sign convention. In the flat case the comparison reverses correctly across each link and the reduction iterates. Under literal Hinge the first oriented choice instead gives a symmetric table.

For the flat rule the three outgoing spokes $u$ at each centre and the table $z$ recover every fine sign. A crossing between two outer children has sign $u z u'$ using their respective spokes. Conversely any settled flat table and any spoke choices lift this way. The two paths then agree and the old votes are preserved. No relation between independently drawn openings or their clock rates is assumed.

### Which missing comparisons can be restored?

Erase both paths in both directions. Supply the remaining flat table and old votes to the [reader](routes.py). A leaf of the erased graph on **old corners** has one unknown factor in a known product. Fill it and remove that edge. An erased forest is therefore recoverable. On any erased cycle reversing every missing comparison on the cycle preserves every vote. Both completions lift. In the triangle test two such openings settle without repairs. Their surviving comparisons coincide and twelve directed fine receipts differ. The ambiguity concerns the restricted input to the reader. A reader of all fine packets has more information. A symmetric table also admits parity checks, so erasure recovery alone cannot select a vote.

## 2b · Shared events

On the [sixty calibration runs](receipts.json) counts and the first means sufficed with the target supplied. Each home retained all sign triples compatible with its weighted sum. Facing signs and corner votes eliminated alternatives. [Local elimination](routes.py) can stop undecided on other openings. All these answers matched the lane signs. The two paths gave the predicted relation in all 122,760 undirected comparisons. Under the flat control 20,490 erased sides were recovered. Counts, spokes and the restored table predicted 2,455,200 later words in batches 2 through 6. The erasure reader does not get the calibration means.

There is also a direct return test. Start settled, reverse a spoke of the source centre and root the tree at a corner of that spoke. Repair restores it and adds one count at both ends. The outer endpoint cannot reach the neighbouring centre in three steps. It would have to cross twice between old homes before the final spoke, forming a triangle of old neighbours. There is no such triangle. From the centre the first change is three and each forward reply doubles it. At each receiving centre the two lanes change by $12P$ and $12Q$, the third by zero. The sum has magnitude 24 for flat and zero for literal Hinge. All 600 predictions on Levels 1 and 2 agreed. The receiving mean changes by eight in magnitude or by zero respectively.

## Replay

Run from the repository root with the pinned Python dependencies.

~~~sh
python -B -m model.candidate_laws.hinge.route_recovery.replay
python -B -m model.candidate_laws.hinge.route_recovery.means
python -B -m model.candidate_laws.hinge.route_recovery.pairs
python -B -m model.candidate_laws.hinge.route_recovery.blocks
python -B -m model.candidate_laws.hinge.route_recovery.reports
python -B -m pytest -q -W error model/candidate_laws/hinge
~~~

These are fresh executions of Hinge on complete screens. [The controller](replay.py) visits one corner and one home at a time with the published integer procedures. For these short runs the largest possible absolute word at batch eight is bounded by $5\cdot5^8$, using the absolute row sum. Each SHA-256 covers the concatenated batches starting at zero, in run order, then home and lane order, as little-endian signed 64-bit integers. The replay compares exact integers. There is no sampling error in these finite comparisons. The proof of the inverse specifies where it extends beyond those runs. A common order of receipts leaves physical duration, distance and curvature open.

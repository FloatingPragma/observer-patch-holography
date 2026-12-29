# Can the other observers recover a missing response?

**Archived on 29 December 2026.** [Level-indexed repair](../../candidate_laws/level_indexed_repair/README.md) is the OPH reference repair law. The results below belong to this experiment on Janus and its stored spheres. See [the archive](../README.md#janus-and-its-experiments).

**Yes, for one absent observer in the Janus Recall experiment.** Give the others two early readings of each other's signals, including their own returns. Withhold the contact map, all data from one receiver and every release by that same observer. The others recover which pairs can talk directly, which of those pairs use memory and every later product of first signs. The readings come from separate controlled releases with a common opening, one per sender. The correspondence of names across those releases is supplied. The products follow a binary recurrence that no pole draw enters, and exact recovery follows from it. Two missing names can remain indistinguishable. At fixed opening an additional launch cannot change the probe's propagation in this channel.

Janus Recall is an experimental relative of [Janus](../janus/README.md), the reference law. The final law remains open. This is a finite classical response on a supplied screen. No clock calibration or spatial dimension follows from the response alone.

[Plan](PLAN.md) · [Repair](law.py) · [Readers](reader.py) · [Missing observer](erasure.py) · [Experiments](trial.py) · [Receipts](results.json) · [Scorecard](SCORECARD.md)

## 1 · What should a contact remember?

The [counter limit](../janus_carry/README.md#can-a-longer-counter-restore-the-timing-signal) gives a reason to change a specific assumption. Let an earlier disagreement trigger a response even if the two readers now agree.

At each home, multiply the first signs of the three pages in one word. Use bit 1 for a negative product. Both ends of a contact choose the same starting state by comparing their opening products. The next word is the launch. At each subsequent word use the latest pair of products and this table. Act before changing state.

| State | Act on agreement | Act on disagreement | Next on agreement | Next on disagreement |
| --- | --- | --- | --- | --- |
| 0, start on equal openings | No | Yes | 0 | 0 |
| 1, start on different openings | No | No | 1 | 2 |
| 2, odd earlier disagreements | Yes | Yes | 2 | 1 |

An action reverses the older first sign for this contact at both ends. Inactive contacts retain their older sign. Use the launch also for its missing predecessor. Apply the [cyclic choice of orientations](../janus_carry/README.md#repair-and-memory) to the three targets. Each provisional sign occurs twice in the product and cancels. All three [Janus services](../janus/law.py) still run with fresh requests and probes. A controlled opening or launch reverses the first pole if the requested product requires it. Ordinary bookings leave those two words free.

The [delivery rule](../janus_exchange/law.py) sends whole words to immediate neighbours and forwards first reports. After $r$ deliveries a home knows exactly the origins within $r$ contacts by induction. All homes reach full coverage after five or eleven deliveries on the two charts. Each takes a final receipt. A shortest unfinished book can always advance and each new word depends only on earlier words. Thus every choice of ready home terminates with the same books. The [checks](test_recall.py) compare three schedules. Each reply is written once.

### Why these three states?

The [finite calculation](test_choice.py) uses a restricted design class. Fix the two quiet starting states under agreement. Require a permutation on each input, so agreement must fix the third state too. Allow the third state to act on agreement. This leaves 6 permutations and 8 output triples on disagreement. The check includes the other 48 tables that stay silent on agreement.

On 80 homes use no marks, a single mark at 0 or 3, the eight marks from the counter test and two seeded sets of forty. Require all one and two contact responses by the tenth position. At least one of the two single marks must change a response between two neighbours of the mark. Require the strict arrival orders at every receiver to admit reciprocal pair values separately for each opening.

To check that last requirement assign a variable to each unordered pair. A receiver orders its senders by observed first changes. A strict comparison orders the corresponding two variables. Missing responses and ties impose no constraint. A fixed launch delay at either end can be absorbed by adding both delays to the pair value, since one addend is constant at each receiver. A cycle is impossible for such a description. In its absence, ordering the variables gives values consistent with the strict constraints. The test removes pairs minimal at both ends until it finishes or gets stuck.

Only the displayed table survives. This search uses binary equations. Only the selected rule produced the Recall books here. The result gives no minimum over other detectors, memory conventions or preparations.

## 2a · What does one ordinary history predict?

Work over the field of two elements. Let $u$ be the opening bits and $y_{-1}=y_0=v$ the launch bits. Let $D$ take the difference between the two ends of each contact and $M$ have diagonal $Du$ and all other entries zero. Put

$$
L_0=D^\top(I+M)D,\qquad L_1=D^\top M D,\qquad h_t=\sum_{s=0}^{t-1} y_s.
$$

Immediate contacts compare $y_t$. Stored contacts remember $D h_t$ on those contacts. Multiplying the three page signs gives

$$
y_{t+1}=y_{t-1}+L_0 y_t+L_1 h_t.
$$

The incidence sums cancel in pairs across homes, so each column preserves launch parity. The update on the two signal columns and accumulated sum can be reversed by removing $y_t$ from $h_{t+1}$ and solving for $y_{t-1}$.

Discard every opening and its copies. Pool only the named authors' products from the launch through position 2 on 20 homes or 5 on 80 homes. The chart and alignment are supplied here. Each observed step gives linear equations for $u$ because $M$ multiplies the observed $D(y_t+h_t)$. The [reader](reader.py) keeps opposite global signs tied. Below rank $n-1$ it abstains for the whole booking.

| Homes | Identified out of 16 | Withheld products scored | Errors | Errors using immediate contacts only |
| --- | --- | --- | --- | --- |
| 20 | 8 | 320 | 0 | 156 |
| 80 | 16 | 6,400 | 0 | 3,210 |

These are pooled comparisons of actual books. The prefix test uses no repeated preparation. It identifies a choice of contacts within the supplied model.

## 2b · Can another observer predict the return?

Reproduce the first ordinary opening products on each chart. Prepare a single negative launch at each address in turn with fresh draws. Other products start positive. Let $T_t$ map a launch to position $t$. For $Y(z)=\sum_{t\ge0}y_tz^t$ the recurrence gives

$$
\left[(1+z^2)I+zL_0+\frac{z^2}{1+z}L_1\right]Y(z)=(1+z)v.
$$

The constant term of the matrix is the identity. The formal inverse exists and is symmetric since the matrix is symmetric. Thus every $T_t$ is symmetric even when the two contact operators fail to commute. This predicts the product at home $b$ after a launch at $a$ from the product at $a$ after the reverse launch. The other page signs may differ. The two launches are separate releases. The matches below follow from this symmetry, and each settlement checks the recurrence.

- On 20 homes, 760 withheld readings including 238 active responses all matched. The first ordinary prefix left the contact choices ambiguous.
- On 80 homes, 31,600 withheld readings including 6,395 active responses all matched. The contact choices recovered from the ordinary prefix also predicted all 63,200 directed off-site products. Immediate response everywhere missed 16,922. Swapping contact types missed 13,852.
- With only home 0 marked, the four receivers 12, 17, 16 and 14 each registered both neighbouring launches in this list before full coverage. The strict cycle found in the [Carry comparison](../janus_carry/README.md#a-test-that-uses-only-order) disappears on these four releases. Section 1 selected the table by requiring reciprocal pair values on this opening, which excludes a strict cycle. The four releases check that selection on settled books.

### Why adding delays fails

Use the first change across each direct contact in the same experiments as its cost. On these triangle-free charts this is 1 for an immediate contact and 2 for a stored one. No two-step alternative connects adjacent homes. Add costs along paths and take the minimum. No response was early, but some failed to appear when due.

| Homes | Ordered pairs | On time | Late | Silent through settlement | Of the silent, already due |
| --- | --- | --- | --- | --- | --- |
| 20 | 380 | 276 | 0 | 104 | 2 |
| 80 | 6,320 | 3,938 | 704 | 1,678 | 372 |

The totals include the 60 and 240 direct readings used as costs. All 120 and 480 ordered pairs two contacts apart responded. On the larger chart 12 of these were late.

**Explanation found after inspecting the misses.** For distinct homes the coefficient at the minimum cost is exactly the parity of the number of minimizing paths. Expand the inverse above as a geometric series in the positive-degree part. Each off-diagonal step first contributes at degree 1 or 2 with coefficient one. A diagonal step, a higher term or the extra numerator factor $z$ increases the degree. Only the shortest paths contribute at the minimum. This also proves absence of earlier responses. On 80 homes all 1,076 late or overdue pairs had even multiplicity. Another 496 pairs with more than one shortest path and odd multiplicity responded on time. Cancellation can hide an arrival within the available book.

### Recover one absent observer without a contact map

Repeat with the second ordinary opening. For each absent home omit its entire release and all of its readings. Give the [decoder](erasure.py) only the remaining square panels at positions 1 and 2, including returns. It knows one name is missing, the correspondence of names between experiments, the preparation protocol and the alignment of local words. It has no opening, map or earlier report of the missing home.

Each panel is symmetric and each column has odd parity. Hence rows have odd parity too. Fill the missing entry in each surviving row and then the missing row by column parity. This uniquely determines both full panels. Using $T_0=I$ gives

$$
L_0=T_1+I,\qquad L_1=T_2+I+L_0T_1.
$$

The off-diagonal entries identify every contact and its type for a simple graph in this model. The same operators predict all later products for any launch with that opening. The [tests](test_erasure.py) also compare the decoder with product trajectories of the recurrence on every simple four-home graph and every opening up to a common reversal. No repair is settled on these graphs.

| Homes | Hidden sender products after position 2 | Active | Errors | Errors in the ordinary run | Immediate control errors |
| --- | --- | --- | --- | --- | --- |
| 20 | 800 | 340 | 0 | 0 of 80 | 34 |
| 80 | 51,200 | 11,898 | 0 | 0 of 800 | 412 |

Each missing sender contributes one row at each later position, including its return. The transposed receiver readings also matched. These are the same experiments counted once. All incident contact comparisons agreed with the concealed chart and preparation. For the ordinary run the decoder used the operators inferred with home 0 missing and just the ordinary launch products. That run had already supplied the opening to the apparatus. It tests transfer between preparations with a common opening.

Two limitations are exact. With two names missing, swapping them leaves all visible comparisons invariant. Every one of the 190 and 3,160 swaps changed at least one hidden early reading. Even with all names present, 4 and 63 swaps respectively preserved the entire first panel while changing the second. These ambiguities allow relabelling a hidden chart. A known chart would add information. This is correction of a known erasure in a classical response experiment. It supplies neither correction of arbitrary errors nor quantum error correction.

### What can a source change?

For a background launch $b$, a probe $p$ and a fixed opening, the measured difference over the binary field is

$$
T_t(b+p)+T_t b=T_t p.
$$

The same constraint extends to the full reports under a controlled launch. Hold the opening products and the draw sequence fixed. Reversal of a pole reverses both signs, leaving their verdict and hence the next input direction unchanged. Thus fresh provisional signs are identical between the paired runs. In the launch word toggling a product reverses exactly the two signs at the first gateway. At later positions the change of each first sign in bit notation is its older change plus the change in the action at that contact. The two provisional factors cancel between the runs. Immediate actions depend on the difference of the current products and stored actions on the sum of the earlier differences. Both changes depend only on $p$ and the opening comparisons by the recurrence. Second signs undergo the same flips. Delivery copies the replies and the list of senders depends only on coverage.

Consequently adding a fixed probe acts by a fixed pattern of sign reversals on the whole journal, independent of the background launch and of the choice of draws. This also relates distributions when controlled launches use the same distribution of draws. A nonlinear detector can give a background-dependent reading even under this fixed relabelling. Such a reading needs a control for the detector.

The [matched calculation](trial.py) checks this identity on both charts. Add a probe at 0 to a quiet launch and then to a launch at every odd address. Each before and after pair reuses its draws. The pairs use different draws. The page changes agree exactly between backgrounds. With equal openings, 49 of 360 pages changed on 20 homes and 639 of 2,880 on 80 homes. With the mark, 45 and 541 changed respectively. Change just the opening mark at 0 and six pages change their response at the first position, one at each end of its three contacts. The matching of draws is an audit of the law. An observer has no such control over earlier repairs.

This rules out a change in the probe response caused by another launch **in this product channel at fixed opening**. A change of opening can alter the response by selecting different contact memory. The two effects are distinguishable in these experiments. A claim of source-dependent propagation needs a measured source that changes the probe response after accounting for the instrument. A change of contact preparation alone leaves that premise open.

All counts are exact on the specified finite books. The entries share releases and are dependent. No population error rate is inferred. Local positions order measurements. No independent clock converts them to elapsed time. Agreement here concerns products under the supplied correspondence. Proper time, depth, effective quantum fields, gravitational response, particle identity and mass remain open.

## 2b · Can four observers read a coarser history?

**For every copied opening and launch, the four children of any parent recover its launch and all four later products.** This statement concerns the 20 and 80 home charts. It needs a supplied grouping of four children per parent and a controlled preparation. Other page signs, pole draws and detailed histories differ between the two runs.

Give each child its parent's opening product and launch product. A patch can use its own four books after settlement, including the first reports and direct receipts. No parent readings enter the [decoder](patch.py). Index each fine book from its launch at position 0. Receipt at position $s$ transmits the neighbour's product at position $s-1$.

### Four bits for equal openings

Let $H$ be the central child's launch and $C$ the parity of the three corner products at position 2. At each corner take the received product through outward slot 0. Let $A$ and $B$ be the parities of these three receipts at positions 1 and 5. The parent products from its launch onward are

$
(H,A,H+A+C,H+A+B,A+C+B).
$

Using slot 2 throughout gives the same answer. The 20 single launches span all launch choices. Linear response and both tests on every basis vector establish the formula. The five parent readings have rank four at every home. Any lossless binary summary for every launch therefore needs at least four bits, even for nonlinear encoding of this summary. This bound counts output information only.

On the 20 basis launches, 16 further launches and two controls, both choices recovered all 3,040 post-launch products. Compare a quiet launch with negative launches at the three neighbours of parent 0. The four children of 0 authored identical product histories in both experiments while the first parent response differed. The receipts matter.

### All copied openings

Changing only the opening at parent 0 and its four children breaks the formula on 166 of 1,600 products for each slot choice. The [general reader](patch.py) uses the opening instead. By position 10 the central child has heard all opening products. Reject disagreement within a block. Fix the opening comparisons and treat the 20 parent launch bits as unknowns.

1. Form the linear functionals of the launch that give the central child's launch and the six external neighbours' products delivered at positions 1 through 10.
2. Insert those rows with their observed values into a binary linear system. The other children's launches are copies. All subsequent internal products are determined by these inputs and the local rule.
3. Reduce each target parent row against those equations without inserting the target. Zero remainder means every compatible launch gives the same reading. A nonzero remainder admits two launches with identical input readings and different answers.

The [finite proof](test_refinement.py) propagates the coefficient of each launch bit using the contact table. It checks all $2^{19}$ openings up to reversal at parent 0. Verified rotations of the fine chart preserve the groups of four and induce automorphisms transitive on the parents. This carries the result to all 20 parents. The separate reader builds its coefficients by launching basis vectors. Neither calculation substitutes for running the repair.

| Rank of available launch comparisons through position 10 | 16 | 17 | 18 | 19 | 20 |
| --- | --- | --- | --- | --- | --- |
| Openings up to reversal | 2 | 6 | 1,752 | 121,230 | 401,298 |

All five target remainders vanish in every case. Through position 9 even with the opening known, six opening classes admit different answers. The test replays a witness. Number bits by home from zero. For opening mask 200484, compare launch masks 0 and 455680. The first nine sets of receipts at the children of 0 agree in products. The tenth differs. The final parent product differs. Thus ten is sharp in the worst case for this reader's data, in local positions.

On fresh settlements the reader recovers all 1,600 marked products, all 160 products of the witness pair and all 1,280 products of the 16 mixed preparations, including 670 active readings in that last set. The mixed experiment copies the two initial product columns from ordinary parent books. None of the 16 ordinary fine books meets even the opening copy assumption.

### How much overlap suffices on ordinary fine screens?

The copy assumption fails on ordinary fine preparations, so [this reader](overlap.py) gives each child an independent launch coordinate. Ask what the coarser observers would record in a fresh experiment whose opening and launch come from the finer books. The nonzero linear scalar projections invariant under cyclic rotation of the corners are exactly the centre, parity of the corners and parity of all four. The three corner coefficients must be equal. Use the same projection twice, for opening and launch.

Pool the four children's books, then add all homes one contact out and finally those two contacts out. Read the opening from delivered first reports. Use the pooled launches and all direct receipts from outside the pool. The internal readings follow from these. As before, reduce each parent row against the visible equations. Here there are 80 independent launch bits. Require every position of the parent history to be determined. If one fails, abstain.

The original 16 fine screens helped choose the test. For each of 24 new ordinary fine screens, read each of its 20 patches and then check the predictions against three independently settled parent preparations. The coarse apparatus can access the full launch. The decoder only receives the named pool of fine books.

| Fine books pooled | Centre identified out of 480 | Corners | All four | Full launch identified |
| --- | --- | --- | --- | --- |
| Four children | 0 | 0 | 0 | 0 |
| Plus one ring | 480 | 477 | 479 | 365 |
| Plus two rings | 480 | 480 | 480 | 478 |

With two rings all 5,760 post-launch predictions matched, including 2,854 active responses. Two patches still admit multiple fine launches. The three prescribed coarse experiments differ at 1,455 of 1,920 post-launch locations. Thus the ability to predict a stated preparation does not select which projection to use. The counts apply to these bookings. The exhaustive proof above is confined to the copied preparations.

This comparison supplies the chart, address grouping, patch membership, permitted comparisons and the rule used on the coarser chart. It recovers the predicted product history of an explicitly prepared experiment. A natural relation between levels in one observer's universe remains open.

## 2b · What could change the response of a probe?

The launch calculation gives a constraint for designing a later experiment. It does not show that the added response below occurs in Recall. Fix the opening and one local position. Write $G_i(x)$ for a proposed extra product bit at receiver $i$ relative to Recall for launch $x$. Require three properties.

- Keep every quiet and single launch unchanged.
- Keep total parity, so the sum of all the extra bits vanishes.
- For every background, require the extra effect at $i$ of toggling $j$ to equal the effect at $j$ of toggling $i$. In symbols, $\Delta_j G_i=\Delta_i G_j$ with $\Delta_j f(x)=f(x+e_j)+f(x)$.

The last property strengthens the reverse-launch test. It is an instrument requirement for this calculation. A general interacting field need not satisfy it.

**One contact step cannot suffice.** Expand a Boolean function as a sum of square-free monomials over the binary field. This representation is unique by successively evaluating on inputs of increasing support. The first requirement removes the constant and linear terms. For $i\ne j$ the right side of the reciprocity equation is independent of bit $i$. Thus no monomial of $G_i$ involving $j$ can also involve $i$. If a monomial contains both $j$ and $k$, toggling $j$ shows by reciprocity that $G_j$ depends on $k$. A response confined to immediate neighbours would therefore require the triangle $i,j,k$. Neither chart has such a triangle.

**On four participating homes there is only one nonzero choice.** Within an isolated four-home comparison a quadratic term at $i$ involving $j,k$ forces its two partners at $j$ and $k$ with the same coefficient. There is one common coefficient per triple. The possible cubic terms would each occur at just one output, so parity sets them to zero. Each pair of inputs occurs in two triples. Parity equates their coefficients, so all four triple coefficients coincide. With three or fewer homes no pair can have two such contributions.

The nonzero choice flips each output when at least two of the other three inputs are set. Toggling one input changes another home's output exactly when the two remaining inputs differ. The [independent table check](test_source_limit.py) imposes the comparisons directly on every truth-table entry. The solution spaces on one through four homes have dimensions 0, 0, 0 and 1.

A centre and its three neighbours fit within two contact steps. Sum this term over all such groups. For launches at two neighbours of one centre, only their common centre's group contributes, since the two launch sites have exactly one common neighbour and are not adjacent. The extra response is at the centre and the third neighbour. This gives a falsifiable target for an experiment on two simultaneous launches. Actual delivery, persistence under later repairs, calibration and a physical source interpretation would each require further work.

## Replay

The [receipts](results.json) give starting seed, count, SHA-256 of authored page streams and SHA-256 over the sequence of book digests. Addresses run from zero to one below the home count. The seed increases by one after the listed number of repetitions. Only the matched calculation repeats each seed twice. Each word adds 100,000 to the seed for its [indexed draws](../janus/law.py).

~~~sh
python -B -m model.candidate_laws.janus_recall.trial
python -B -m pytest -q -W error --confcutdir=model/archived_laws model/archived_laws/janus_recall
node model/archived_laws/janus_recall/collider.mjs "$LDC/docs/kernel"
~~~

The [Collider driver](collider.mjs) uses cumulative home signs in place of contact states. The [pinned kernel](https://github.com/muellerberndt/large-defect-collider/tree/dbdd6930eba53271a0022056ac61b8a697fa128b/docs/kernel) executes the three pages of each word and checks their receipts. The driver compares all 484 authored page streams by batch. Python checks the full outer delivery through settlement.

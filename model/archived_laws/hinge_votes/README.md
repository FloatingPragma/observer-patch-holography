# Hinge Votes

**Archived on 24 December 2026.** No excitation that moves after release was shown on this law. See [the archive](../README.md#hinge).

[Plan](PLAN.md) · [Repair](kernel.py) · [Preparation](prepare.py) · [Two phases](PHASES.md) · [Clocks at separate homes](CONTACT.md) · [First arrivals](RAYS.md) · [Behind the first arrival](RELAY.md) · [Local balance](BALANCE.md) · [Range from a single spread](TRACER.md) · [Correcting the first reports](CORRECTION.md) · [Clock of a patch](PATCH_CLOCK.md) · [Native interface](INTERFACE.md) · [Gateway algebra](GATEWAYS.md) · [Reading a hand across a boundary](CUT.md) · [Exterior prediction](STOCK.md) · [Wave coincidence](CROSS.md) · [Reading a rim](RIM.md) · [Inferring the contacts](CONTACT_MAP.md) · [Timing and mixing](TRANSIT.md) · [Record weights](WEIGHTS.md) · [Checks](test_clocks.py) · [Scorecard](SCORECARD.md)

**One local report tells its position in two ways.** At home 192 on Level 4, one reader takes the sum across corners. Another takes only differences. Each uses two reports to calibrate. Each then places the other fourteen in order, even after separate shuffles, gain changes and rounding. The two rates have an irrational ratio. The readers share an apparatus and a prepared pattern. In a [separate comparison](CONTACT.md), two homes identify the messages between them by content and measure a return after two local positions. The experiment leaves open whether either measures proper time. [Six opposing launches](RAYS.md) rule out interpreting the first disturbances as fastest signals of a smooth stationary travel geometry under fixed detector delays. A surface rule predicts the measured arrivals. With a single shortest approach [the spread of three words](TRACER.md) identifies a change in the launch and its range in contacts, independently of the clock. [When paths meet](TRACER.md#when-several-paths-meet), two earlier receivers predict all 882 withheld words. [Three disjoint paths](RELAY.md) let nearby homes time the later wave and predict a hidden lane.

On the [native observer interface](INTERFACE.md) all 420 homes predicted their last hand reading and wave words before the last first reports arrived. The supplied hand measures the count of new pages once the reader corrects for signed messages. The wave stays the same when the free turn stops. [Two nonopposite gateways](GATEWAYS.md) generate the complete supplied port response. Perfectly correcting arbitrary signed traffic on them without a record of the pulses would also erase the free turn.

At fixed total launch square [a comparison between two exterior homes](STOCK.md) predicts an entropy change at home 15. The distribution of every individual journal through version four stays fixed. [Two incoming columns at home 5](CROSS.md) read the same change on the next version. With two unsigned wave readings per receiver the [rim five contacts away](RIM.md) predicts the first change for every variation at the two-mark reference. One receiver can give a false report. The [complete count](WEIGHTS.md) uses fair independent opening sides before conditioning. Proper volume and area remain open.

With one missing wave at each home, [unordered readings](CONTACT_MAP.md) on six releases identified all 4,140 contact endpoints and placed every remaining page. [The next wave](TRANSIT.md) reveals a nonlinear interaction on the four placements. The mean mixing angles at all homes through version five can stay fixed while the journal entropy changes. The wave coincidence still detects the change.

Hinge Votes is archived. The [reference and its control](../../candidate_laws/README.md) remain separate. The final law remains open.

## 1 · What changes at repair

[Hinge Ratio](../hinge_ratio/README.md) remembers which sides reversed. It [cannot start unequal corners](../hinge_ratio/STEADY.md) on a regular disk while keeping the square steady everywhere through two deliveries. Here each corner keeps one bit instead. It records whether its first vote failed. Each home reads a copy for each of its three corners. The number of retained lanes is fixed at two per corner.

1. Supply an oriented triangular screen and opposite signs across each side. At each corner multiply the signs encountered on its directed ring. Save $c_v=1$ for a negative product and zero otherwise. Use the [Hinge repair](../hinge/law.py). In reverse tree order each failing corner reverses the side to its parent, changing both end votes. No reversal alters a finished child. The product of votes is positive since the number of sides is even. This fixes the last vote too.
2. Launch $q_v=2+c_v$ in all five lanes at that corner in each incident home. Take a home with three rows of five words $x_i$. Its total square is $P=\sum_i |x_i|^2$. Set $P_0=5\sum_i q_i^2$, $s=P/P_0$ and $w=(1,1,1,s,s)$. Return the following row for each $i$.

$$
y_i=2w\,\frac{w\cdot x_i}{3+2s^2}-x_i .
$$

3. The first three lanes cross the three contacts with the settled sign of the sender. The common corners match by name and the two remaining corners match each other. Lane three goes to lane four of the next corner. Lane four goes to lane three of the preceding corner with sign reversed. Number lanes from zero. A home can send its next group once it has the three corresponding replies. Fair delivery with ordered contacts gives the same finite prefixes by induction.

The reflection preserves $P$, so repeating it before routing recovers the input. Routing is a signed permutation. Globally the square stays fixed. Locally it changes by the received external square less the sent external square. On ordinary openings, [two readers](BALANCE.md) agree on the changing ratio through nine groups at all 420 homes tested. One balances the squares. The other reads incoming sums and the directions of the common replies. With all opening votes positive, [one extra parity bit](BALANCE.md#a-case-where-one-more-bit-is-necessary-and-sufficient) is necessary in the worst case and sufficient at the second reading. The interpretation of the square as energy or work remains open.

## 2a · What reaches a reader

A home receives nine signed words per group. Only the test controller sees the preparation chart and selects the opening. The [two readers](reader.py) receive disjoint linear projections of the same words at one home. A delivery number labels a test answer. Neither reader gets it as input.

The [experiment](trial.py) uses the complete spheres at Levels 2, 3 and 4, with 320, 1,280 and 5,120 homes. Run the pilot, the preparation and the erased control through the repair. For each pass, the [integer execution](../hinge_ratio/enclosure.py) rounds each send before transfer to 96 fractional bits. An independent execution recovers $c_v$ from the parity of repairs touching $v$, gathers by endpoint names and rounds each rational send. Compare every lane after each transfer, including retained words. On Level 2 also compare every delivered word in the marked passes against an unrounded rational execution. The [error bound](../hinge_ratio/PATCH.md) uses only $P_0>0$ and a fixed pair of retained lanes. Each home may have a different $P_0$.

## 2b · Shared questions and reference

The first absolute words identify the transmitted corner bits. Neighbours can compare them on a supplied address chart. The [first reports](CORRECTION.md) even permit correction of some false copies. The signed reports have a smaller margin. On the same fair ensemble [the joint first reports have equal weights](PATCH_CLOCK.md). A single receiver loses up to three signs on a Level 0 comparison. Restoring those signs cancels an apparent entropy response to a corner bias. The written records alone supply no moving modular clock.

For a fixed tree, settled signing and any even set of failed corners there is exactly one opening with those data. Starting from the settled signs, reverse the tree side of each subtree with odd failure parity. Each corner then has the requested opening vote. Uniqueness follows by removing leaves. Under independent fair opening signs this gives the uniform distribution on even masks, independently of the settled signing. This statement concerns the whole opening ensemble. The phase experiment deliberately chooses a particular pattern.

For an independent fair bit reference $U$ on all corners and a law $Q$ supported on even masks, $D(Q\Vert U)=D(Q\Vert U_{\rm even})+\log 2$. Thus the uniform even law uniquely minimizes relative entropy on that support. All proper subsets also have exactly the same marginals under $U$. Local marginals alone miss the parity constraint. For example, weighting the first bit by two to one in the reference changes its conditional odds to two to one. The joint support, reference and comparison cover matter. This coarse calculation leaves the full OPH update open.

## Replay

From the repository root with the model dependencies installed, run

~~~sh
python -m model.candidate_laws.hinge_votes.trial
python -m model.candidate_laws.hinge_votes.correction
python -m pytest -q model/archived_laws/hinge_votes model/archived_laws/hinge_ratio/test_steady.py
~~~

Compare [phases.json](phases.json) and [correction.json](correction.json). Each lists its own seeds and SHA-256 digests. The rounded digest takes the signed hexadecimal integers in home, corner and lane order, comma separated with one newline per delivery. The exact digest uses hexadecimal numerator and denominator with a slash and one line per row. These are fresh executions of Hinge Votes. They use no production archive.

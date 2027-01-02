# How large must a group of mutually influencing copies be?

**2a · Partial result for [Physics Commons PC-4369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Record probabilities](blocks_selection.py) · [Influence graphs](blocks.py)**

**Three copies are necessary and sufficient** at half success. The [six-setting experiment](THREE_TEST.md) gives $3/2$ against the local bound $95/64$. The [second experiment](SECOND_TEST.md) extends the conclusion down to $p>0.4945918942$ within the range through one half. The general sequential locality problem remains open.

[A necessary and sufficient table test at half success](PRIOR.md) · [Which sign queries can help?](PENDING.md)

[Mutual influence at arbitrary copy number](INSERTION.md) · [Failure records and a five-copy example](CYLINDERS.md)

Suppose that Bob can use an earlier answer to change a later question. How many copies of the experiment must influence each other before Alice and Bob can record a Bell violation?

Take [Titov’s word experiment](https://github.com/DTitovAI/physics-commons-research/blob/cff1292a442a4bbcc01730b22a27619b3090fbe2/pc-4369-locality-cutoff/proof.md) with two coordinates. Write the success probability as $p=1/4+\epsilon$, with $0<\epsilon\le1/4$. Under the compatible-demand condition below, a violation requires **more than $1+1/(4\epsilon)$ copies in one strongly connected component** of some Bob policy. For example at $p=3/8$ a component must have at least four copies. Any number of groups of size at most three, with arbitrary influence between groups in one direction, still gives a local test.

[Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3280) obtained the corresponding bound on the **total** number of copies for unrestricted tests. They also handle arbitrarily many copies under recursive elimination of one copy at a time. Here we give a way of combining groups that can have internal cycles and no first copy to eliminate.

The [question of Gallego et al.](https://arxiv.org/abs/1308.0477v2) asks whether locality in every permitted test on every finite number of copies forces a shared time-ordered local description. The result below leaves that question open. Its inputs are experimental probabilities. Their realization by the microscopic law is a separate premise.

## The experiment and the graph

On a single copy Alice asks $(i,b)$, with $i\in[k]$, $b\in\{0,1\}$. Bob submits a word $y\in\{-1,1\}^k$, receives a success flag of probability $p$ and then asks for index $j$. He receives a fair sign $z$ on success and $+1$ on failure. Conditional on his record, Alice’s sign is $zy_j^b$ on a matching success $i=j$ and fair otherwise. These are joint probability specifications.

A time-ordered local model must decide success before Bob chooses $j$. On each deterministic Alice table a success requires $A(j,0)A(j,1)=y_j$ for every possible later choice. Different words therefore need disjoint success events, giving $p\le q=2^{-k}$. In an ordinary Bell simulation Bob can sample an entire local record after receiving his external setting. The sequence of calls that he simulates must still respect the policy.

Condition on a full preparation record with positive probability, including any coins shared before the external settings. Its likelihood factors by copy along the prescribed path. Untouched copies keep their product law. Once Alice has finished on a copy, only a one-party continuation remains. If only Bob’s first call was made, on success one can share independent fair signs $V_i$ and use $V_i y_i^b,V_j$ for the remaining answers. On failure Alice needs a fair coin. One can sample these local resources in advance and average over preparation at the end.

Fix Bob’s external setting, coins and such resources. Complete unused calls after his intended record. A prescription lists every flag and every successful sign by copy identity. Replaying it determines the chronological record. The flags have product law, and prescribed signs on successes have the fair product law given the flags. Conditional on this record, any one fixed Alice question per copy gives the product of the stated conditional laws. This suffices for adaptive Alice since a particular path fixes all her questions.

**Compatible demands.** On a successful copy $h$ the demanded sign is $y_{h,j_h}$. For this fixed policy require that all occurrences of the same index on the same copy demand the same sign across prescriptions. A single word per copy then supplies every needed sign. Simulate the original choices internally and use these fixed words for the probability calculation. The words can differ across external settings and copies.

Draw an arrow $h\to l$ if, on some prescription, changing only $h$’s successful sign changes the index asked on successful copy $l$. Use the union over all flag patterns. A strongly connected component is a maximal group in which every member can reach every other by arrows. The order can differ between prescriptions. Dependencies through flags have no size restriction.

## A bound that also allows some signs to be fixed in advance

In each policy choose $m$ indices per copy, $0\le m\le k-2$, before seeing the untouched tables. Call them protected. For every assignment of signs to these indices, substitute the assigned sign at each protected success. When that occurs, ask a fixed unprotected dummy index on the same copy and ignore its answer. Construct the graph as above for the resulting indices, including dummy indices. When $m=0$ this is the original graph.

**Theorem.** Let $B\ge2$ be an integer. Suppose every policy in a finite test has compatible demands and admits a choice for which every resulting component has size at most $B$ for every assignment. The test is Bell-local whenever

$$
 p\le \frac{2^{-k}}{1-2(1-2^{1-(k-m)})/B}.
$$

With $k=2,m=0$ the right side is $B/[4(B-1)]$. Taking $B=\lfloor 1+1/(4\epsilon)\rfloor$ proves the opening claim.

### Common Alice records

Share independent fair signs $U_{hi},R_{hi}$ across copies and indices. Alice always answers $U_{hi}R_{hi}^b$. Write $d=k-m$, $u=2^{-d}$ and $r=2^mp$.

We use the following finite result from [Zhang and Cui, Theorem 1 and sections 2–4](https://github.com/DelicateNorman/pc-4369-feedback/blob/45f7e0283404c47f615bc596451771ec5b847501/submission/proof.md). For at most $B$ copies on $d$ indices and $r\le u/[1-2(1-2u)/B]$, Bob can simulate a complete record jointly with these Alice tables in the sense of one question per copy. We only need fixed words, all flags first and an arbitrary causal sign tree for each flag pattern. The common prior is essential. In that construction the ordinary rate-$u$ copies use equality of $R$ with the submitted word, zero-rate copies always fail and up to two exceptional copies use the same tables with rejection and another trial. The choice of the mixture component is private to Bob. Padding by unused copies gives smaller groups.

### Combining components

Fix the protected assignment and work on the reduced alphabet. Induct on the number of copies, starting with none. Take a component $D$ with no outgoing edge to another component.

1. For each candidate successful subset $S\subseteq D$, simulate all outside copies by induction, on the same outside tables with fresh coins for each proposal. Insert flags $S$ and provisional positive successful replies in $D$. This only restricts the prescription map. It cannot add edges. For fixed flags and outside replies the outside indices agree for every internal sign vector, by changing one sign at a time.
2. Freeze the outside tables and every proposal. For each possible $S$, replay with the corresponding outside flags and replies as constants, asking for signs inside $D$ in the order requested. This is a causal sign tree for that $S$. The fixed words let the internal simulation request every flag first. The finite result applies on the independent tables of $D$, since $|D|\le B$.
3. Keep only the outside proposal for the realized $S$. Replay the final prescription to recover the actual chronology.

To verify selection, conditional on the frozen outside data the probability of $S$ is exactly $r^{|S|}(1-r)^{|D|-|S|}$. Thus selecting $S$ preserves the joint law of that proposal and the outside Alice tables. Given the frozen data and $S$, the internal sign and Alice probabilities depend on the frozen data only through the selected outside flags and replies. At fixed selected flags and replies this internal factor comes out of the average over hidden proposals. The outside factor is the induction hypothesis with unchanged indices. This gives the required joint probabilities even if changing internal signs changed the order of calls.

### Restoring protected questions

Retain copy $h$ if every protected $R_{hi}$ matches its fixed word. This has probability $2^{-m}$ independently per copy. Freeze **only the protected tables**. Substitute protected $U_{hi}$ signs, force failures on discarded copies and use the preceding construction at rate $r$ on the retained copies. Forcing failures only restricts the graph. Averaging gives independent flags of rate $p$.

Given the protected tables and flags, the reduced replies are independent fair signs on successes. Summing out ignored dummy signs makes every unprotected Alice reading on a dummy copy fair. On a fixed original path, the remaining reduced probabilities use no unread protected $U$. A protected success reveals a fresh fair $U$ since the copy has supplied no earlier sign. The path fixes just these revealed masks. All other protected $U$ remain independent fair even given retention. At a matching protected index the required relative sign holds by retention. This gives the original conditional probabilities for the same Alice prior across policies.

## Two exact controls

**A four-copy policy with no elimination pivot.** Take $k=2,m=0,p=1/2$. Bob gets all flags first. The flags at 2 and 3 select the indices at 0 and 1. The signs at 0 and 1 select the order and questions at 2 and 3. The first of these last two answers can change the other question. The sign graph has all four arrows from the first pair to the last pair and both arrows between 2 and 3. Every copy affects another label on some prescription. The largest component has size two.

[Run the record test](blocks_selection.py) with `python3 -IBS blocks_selection.py`. For all 65,536 Alice tables the simulation groups the results into 81 Bob records. For each record, take every product of the identity or one of four Alice answers per copy. All $81\cdot5^4=50{,}625$ unnormalized moments agree with the target, including the probability of each record. These moments determine the probabilities for every allowed Alice setting vector by expanding the sign indicators. Skipping the rerun after a rejected proposal produces an impossible answer on table 259.

**Two triples that communicate.** Take $k=3,m=1,B=3$. Protect index 1, use 2 for dummy questions and take fixed words. Arrange triples $(A,B',C)$ in a ring. For exactly two successes in a triple, use the directed edge between them in $A\to B'\to C\to A$. Ask the source at index 2 and let its sign choose 2 or 3 at the target. When all copies succeed, ask every $A,B'$ at index 1 first. At each $C$, compare the preceding triple’s $A$ sign with the current $B'$ sign. Ask 1 on agreement, otherwise 2 for a positive preceding sign and 3 for a negative one. For remaining cases ask 1.

The original graph links the triples in both directions of reachability around the ring. After fixing the protected signs the triples separate. Thus an arbitrarily large original component can still pass this test at $p=3/16>1/8$. [Run the graph check](blocks.py) with `python3 -IBS blocks.py` for the six-copy example. It verifies all 729 prescriptions in the original graph and for each of the 64 protected assignments.

The lower bound concerns mutual reachability. A component can be much larger than its longest simple cycle. Conflicting demands or unbounded components beyond the theorem remain candidates for a stronger test. No violation is proved there.

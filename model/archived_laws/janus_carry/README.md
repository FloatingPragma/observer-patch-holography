# Can an earlier disagreement change a later signal?

**Archived on 29 December 2026.** [Level-indexed repair](../../candidate_laws/level_indexed_repair/README.md) is the OPH reference repair law. The results below belong to this experiment on Janus and its stored spheres. See [the archive](../README.md#janus-and-its-experiments).

**Yes. On 80 homes, a reader that pools the visible replies of all homes predicted five withheld readings at every home in all 32 ordinary runs.** It saw neither the first words nor copies of those words. A single home with its direct receipts predicted its own final reading in 2,543 of 2,560 cases and abstained in the other 17. The rule writes these readings, so the counts measure how far the visible readings determine the withheld ones. In a separate experiment the first responses of four receivers are compared across two separate releases each, and their order rules out reciprocal travel with fixed launch delays and monotone receiver clocks. The measured changes are in the observers' replies. Waiting for another disagreement can produce them.

Janus Carry is an experimental relative of [Janus](../janus/README.md), the reference law. The final law remains open. This test establishes neither physical duration nor gravity. The response has a classical explanation.

[Plan](PLAN.md) · [Repair](law.py) · [Readers](reader.py) · [Experiments](trial.py) · [Order test](cycle.py) · [One-bit limit](#a-limit-for-every-rule-in-this-one-bit-class) · [Longer counters](#can-a-longer-counter-restore-the-timing-signal) · [Receipts](results.json) · [Tests](test_carry.py) · [Scorecard](SCORECARD.md)

## 1 · What is the least memory for pairing?

Each home writes three pairs of signs, one pair for each neighbour. Multiply the first signs of the three pairs. A negative product gives one bit set to one. Each end of a contact can compare the two homes' bits.

Suppose a contact must act once per **pair** of disagreements, letting intervening agreements pass. A stateless response to a single disagreement cannot distinguish the first from the second. Two internal possibilities suffice. Toggle on disagreement and act when the toggle clears. Any deterministic two-state solution must distinguish even from odd disagreement counts, so the transitions are forced up to names. Choosing to pair disagreements is a design choice. Counting every disagreement gives the control.

### Repair and memory

Use the oriented 20 and 80 home charts and the [Janus service](../janus/law.py). Adopt the two-entry memory and cyclic signs of [the Echo experiment](../janus_echo/README.md). Every word uses the next three fresh questions and private probe axes. Retain the signed request after each verdict. The first two words use ordinary pole orientations unless a preparation fixes their products. To set a product, turn the first pole over only if necessary. A turn reverses both reported signs and leaves the verdict fixed.

1. Count the disagreement at the first word as a possible unmatched one. This is the opening. The second word launches the signal. Each home also uses this word as its missing older signal.
2. On receiving the neighbours' latest words compare each to the home's corresponding word. At a contact that completes a pair, reverse the first sign from two words back at that gateway. Otherwise retain it. These are three target signs $s_i$.
3. Compute the provisional first signs $b_i$ at the fresh poles in gateway order. Turn pole $i$ by the sign $s_i b_{i+1}$ with cyclic indices. Perform all three services, including their pulses and returned verdicts. The resulting first signs are $s_i b_i b_{i+1}$. Each provisional sign occurs twice in the product.

The two endpoints use the same disagreements because the [Exchange delivery](../janus_exchange/law.py) conveys both signs and the verdict. Each new entry reads only earlier neighbouring entries. Each also forwards the first consistent word of every newly heard origin. After entry $r$ the known origins are those at most $r$ contacts away, by induction. At the first entry that starts with complete coverage the home takes the final receipts and stops. All homes have the same maximum distance on each chart, five or eleven. The shortest unfinished book can always advance. The total number of entries is bounded, and induction fixes every reply on any choice of ready home. The [checks](test_carry.py) compare three schedules and the full distance shells. No scheduler position enters a detector.

The independent fresh pole orientations are fair conditional on the verdicts, by the equal weights of opposite poles. Each compatible first-sign triple then has two of eight possible provisional triples. Thus any one or two slots of a new word retain the ordinary marginal law. The third is constrained. This gives maximum conditional entropy on those four triples. The geometric pole weights are supplied. A general quantum measurement rule and the full A3 minimization remain open.

### The observable equation

Write $u$ for the opening product bits. Let $y_0$ be the launch and $y_{-1}=y_0$. Positions count local signal words. For an edge $ij$ write $(Dy)_{ij}=y_i+y_j$ over two elements. Let $\partial$ sum incident bits. The two endpoints' unmatched bits are $D p_t$ with $p_0=u$. The product calculation gives

$$
p_{t+1}=p_t+y_t,\qquad
y_{t+1}=y_{t-1}+\partial\big((Dp_t)(Dy_t)\big).
$$

The multiplication is contact by contact. Every completed pair contributes at both ends, preserving the total parity of the launch. Given $p_{t+1},y_t,y_{t+1}$ the first equation recovers $p_t$ and the second recovers $y_{t-1}$. This inverse concerns the binary update. The service uses no matrix or global product vector. Flipping all opening bits leaves $Du$ unchanged and is invisible to every subsequent product reading.

## 2a · What the ordinary books predict

Use 32 complete settlements at each size without prepared products. Hide the opening and every forwarded copy. Count positions from each home's launch. The supplied alignment identifies corresponding entries when pooling.

**One home.** Keep all eight assignments of the three initial contact bits. As direct receipts arrive, discard assignments inconsistent with a known reply by the equation above. Give the last direct inputs before the withheld reply. Predict only if all remaining assignments agree. Each endpoint can separately report an initial bit when all its assignments agree on that bit.

| Homes | Correct final predictions | Abstentions | Changes among predictions | Both ends identify the bit | At least one end |
|---|---:|---:|---:|---:|---:|
| 20 | 406 / 640 | 234 | 208 | 352 / 960 | 742 / 960 |
| 80 | 2,543 / 2,560 | 17 | 1,259 | 3,787 / 3,840 | 3,827 / 3,840 |

All definite local answers agree with the withheld readings. Responding immediately to every disagreement gives 270 and 1,108 errors over the respective full sets.

**All homes together.** Each observed transition gives linear equations for $u$ because $p_t=u+\sum_{j<t} y_j$ and $Dy_t$ is known. A predicted bit is forced precisely when its equation reduces against the known equations without a free variable. A nonzero remainder admits both answers. Continue until the first unresolved column. The [small-graph test](test_carry.py) independently enumerates every possible opening and checks the stopping point.

| Homes | Visible positions | Full rank up to a common flip | Complete withheld sequence | Whole columns predicted |
|---|---|---:|---:|---:|
| 20 | 0–2 | 20 / 32 | 21 / 32 | 43 / 64 |
| 80 | 0–5 | 32 / 32 | 32 / 32 | 160 / 160 |

The 12,800 predicted bits on the larger screen are correlated within 32 runs. The counts measure coverage on these bookings. They are no estimate of success on larger screens.

## 2b · A second way to read a contact

Take a path $a,b,c$ of length two. On these charts there is no other two-contact path from $a$ to $c$. Launch with only $a$ negative. If $m=Du$, then $b$ changes at position one exactly when $m_{ab}=1$. Until then the contact $bc$ saw agreement. At position two the change at $c$ is therefore $m_{ab}m_{bc}$. Repeat with $u_a$ inverted and fresh private draws. Adding the two answers gives **$m_{bc}$**. The second run need only reproduce the other opening products and the launch. Repeating without inversion yields zero.

Choose senders by greatest gain in independent edge comparisons, breaking ties by lowest address. Four senders on 20 homes and fifteen on 80 connect all homes. The reader receives only the two answers from each distance-two detector. It integrates the differences, checks every cycle and fixes one arbitrary sign. Use the first four ordinary openings per size as reproducible preparations. Reveal their launch products only for the subsequent forecast.

| Homes | Nonzero differences | Withheld product errors | Immediate response errors | Frozen initial accounts, errors |
|---|---:|---:|---:|---:|
| 20 | 46 / 96 | 0 / 320 | 152 | 118 |
| 80 | 182 / 360 | 0 / 3,200 | 1,558 | 1,436 |

The controls in this table are predictions on the same recorded inputs. The following comparison also executes the immediate service to settlement.

### Can fixed endpoint delays explain the readings?

On 80 homes use four terminals with all four sender–receiver distances two contacts. Launch separately at each terminal and record where each other home's own product first changes. In the example the senders are 4 and 6, the receivers 3 and 5, and home 0 alone has a negative opening product in the marked arm. With rows for senders and columns for receivers, the first positions are

$$
T_\text{plain}=\begin{pmatrix}7&7\\7&7\end{pmatrix},\qquad
T_\text{marked}=\begin{pmatrix}2&6\\7&7\end{pmatrix}.
$$

The alternating sum of the four changes is $-4$. Any change expressible as a sender shift plus a receiver shift gives zero. The [40 ordered quartets](trial.py) for marks 0, 3, 76 and 79 give the same table. Reversing the four routes in the marked arm gives 2, 7, 6, 7 in every quartet. In the example the launch at 4 first changes home 5 at position 6, and the launch at 5 first changes home 4 at position 7. The launch at 3 first changes home 6 at position 6, and the launch at 6 first changes home 3 at position 7. The plain arm gives seven in both directions. Immediate service gives four twos in both arms. These positions are record comparisons. A nonlinear clock could invalidate an additive interpretation.

### A test that uses only order

Take the cycle **12, 17, 16, 14** and mark 0. At each receiver compare two releases. One starts at the preceding home in the cycle, the other at the following home. Inspect only the first change of the receiver's own product and whether the receiver then holds a word from every origin. The [reader](cycle.py) uses no position numbers.

| Receiver | Launch at preceding home | Launch at following home |
|---|---|---|
| 12 | Before complete coverage | At complete coverage |
| 17 | Before complete coverage | At complete coverage |
| 16 | Before complete coverage | At complete coverage |
| 14 | Before complete coverage | At complete coverage |

All 60 oriented copies gave this strict ordering. No arrival was missing. These are symmetry checks of a cycle found by searching the recurrence. Removing the mark gave each direction two early responses. The comparison uses a fixed local coverage threshold across the two launches, which the origin delivery rule guarantees in each book.

Suppose the reading at $j$ from $i$ is a nondecreasing function $f_j(s_i+d_{ij})$ with arbitrary sender delay $s_i$ and reciprocal costs $d_{ij}=d_{ji}$. The function can include fixed receiver delay, nonlinear clock conversion and rounding. Each strict order forces

$$
s_{j-1}+d_{j-1,j}<s_{j+1}+d_{j+1,j},
$$

where indices run around the cycle. Summing gives identical totals on both sides. Thus **no such reciprocal description** works on these four comparisons. A source-dependent receiver, history-dependent relay or nonreciprocal propagation escapes this exclusion. The contact memory itself gives a relay explanation. The experiment leaves flight time, proper duration and a physical source of curvature unresolved.

## A limit for every rule in this one-bit class

**No choice of the two truth tables below passes all three tests on the 80-home chart.** This is a finite calculation on a specified class. The Janus Carry trials above are the only settlement evidence used for the cycle. The other cases are counterexamples calculated from binary equations.

Keep the launch convention, the older product in the update, the contact graph and the first-change reader. Give each contact one bit initially equal to the difference of the opening bits. Agreement emits nothing and leaves the bit alone. On disagreement apply the same functions on every edge. Emit $f(m)$ at both ends, adding it to the older products modulo two, and then store $g(m)$. No other inputs enter the functions. The tests require all of the following.

1. Changing the opening mark can change a later product reading at fixed launch.
2. On the plain and single-mark screens every neighbour can reach its neighbour with a single launch, including a marked receiver.
3. Within each preparation the strict arrival comparisons admit reciprocal costs with arbitrary fixed sender delays and monotone receiver functions. Only compare arrivals present in the records.

There are four choices each for $f$ and $g$. Eight have constant $f$ and cannot pass the first test. Otherwise write $z$ for the unique silent state. Four cases have $g(z)=z$. If $z=0$, all contacts on the plain screen remain silent. If $z=1$, the three contacts at the mark remain silent. Either stops a required signal. In the remaining four cases the same strict cycle argument applies.

| $f(0),f(1)$ | $g(0),g(1)$ | Mark | Receivers in cyclic order | First change from previous / next sender |
|---|---|---|---|---|
| 0, 1 | 1, 0 | 0 | 12, 17, 16, 14 | 7/10, 9/10, 7/10, 9/10 |
| 1, 0 | 1, 0 | absent | 0, 24, 14 | 5/7, 5/7, 5/7 |
| 0, 1 | 1, 1 | 0 | 4, 19, 8, 15 | 4/7, 7/8, 4/7, 7/8 |
| 1, 0 | 0, 0 | 0 | 8, 5, 10, 25 | 8/10, 6/7, 7/8, 8/9 |

The [finite check](test_contact_class.py) calculates these witnesses twice, first with a bit at each edge, then with disagreement counts and a precomputed sequence of outputs at each endpoint. The strict orders exclude reciprocity for this detector even when updates may erase memory. A different detector, a different contact update on agreement or more memory lies outside the result. In particular, reciprocity of first changes is an extra ranging hypothesis. OPH does not require every detector to obey it.

## Can a longer counter restore the timing signal?

**Counting more disagreements cannot retain a mark-dependent first arrival across two contacts under the following tests.** Allow arbitrary deterministic memory at a contact. Start every contact in the same condition. Advance its memory only on disagreement, by the same transition each time. The opening comparison consumes an occurrence if the opening bits differ. Discard its output. After launch each disagreement can toggle the two older products according to its occurrence number. Agreement neither emits nor advances memory. Keep the 80-home chart and one negative launch product.

Require every one-contact and two-contact receiver to respond by the final reply. Require the observed first arrivals to admit reciprocal costs with monotone endpoint readings as above. Test these requirements even for the opening with negative products at homes **8, 9, 22, 32, 35, 36, 73 and 79**. This pattern was selected by searching for counterexamples. These are additional instrument requirements for this argument. They go beyond the preceding one-bit test and do not assume that every OPH signal must satisfy reciprocity.

There are ten updates after launch. A contact can therefore use at most eleven outputs, including the opening. Its entire behaviour here is covered by one binary word of length eleven, however large the internal memory. The [finite check](test_counter_limit.py) eliminates words by just ten required arrivals and six forbidden strict cycles of three receivers each. It takes the following steps.

1. For each of the 22 senders in those checks, compute all 2,048 responses in parallel. Each bit position in an integer represents one possible rule. At a disagreement consume the next output at that position. At every update record which receivers have ever changed since launch.
2. Keep the rules giving a response on each of the ten named paths. This leaves 1,168 words. For the six oriented triangles discard a rule only when **all six arrivals are present** and each receiver sees its preceding sender earlier. Missing responses supply no order. The successive counts are 656, 400, 280, 184, 152 and 128.
3. Exactly the 128 words beginning with four ones pass this subset of tests. Every agreement stays idle and every disagreement acts immediately through the first three updates, even when the opening used one occurrence. All opening patterns must therefore give the same responses through position three for a given launch. At a neighbour the first change comes at one. At distance two the unique two-contact path gives the first change at two.

This is a necessary condition. The 128 words need not pass the remaining tests. Later responses can still depend on the opening. To change the early signal while keeping the tests, a repair must use information beyond disagreement count or change another assumption such as the detector.

## Replay

[The receipt](results.json) lists the first seed, count, page digest and journal digest for each batch. Seeds increase by one within a batch. The indexed [Janus inputs](../janus/law.py) add 100,000 per word. The 628 bookings include controls and rotations. The page digest covers the concatenated Janus bytes in booking, word, home and gateway order. The journal digest covers concatenated binary SHA-256 digests of the ASCII Python representations of the complete books.

~~~sh
python -B -m model.candidate_laws.janus_carry.trial
python -B -m pytest -q -W error --confcutdir=model/archived_laws model/archived_laws/janus_carry
node model/archived_laws/janus_carry/collider.mjs "$LDC/docs/kernel"
~~~

The [Collider driver](collider.mjs) uses cumulative home products instead of contact flags. It executes each word through the [pinned Janus kernel](https://github.com/muellerberndt/large-defect-collider/tree/282776cce1fd66a88e64491677c5d403f0214f79/docs/kernel), checks the kernel's receipts and compares every batch of authored pages. Python independently runs Carry delivery through settlement and checks each home against the graph distances. The kernel alone does not implement the outer Carry delivery rule.

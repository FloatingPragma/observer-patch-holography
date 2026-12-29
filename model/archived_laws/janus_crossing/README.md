# Can another signal change what reaches an observer?

**Archived on 29 December 2026.** [Level-indexed repair](../../candidate_laws/level_indexed_repair/README.md) is the OPH reference repair law. The results below belong to this experiment on Janus and its stored spheres. See [the archive](../README.md#janus-and-its-experiments).

In Janus Crossing the answer is yes on a prepared 80-home screen. Homes 0 and 29 count five changes on their local instruments before or at the first incoming marker. A change away from both ends reduces this to three in both directions. The very same two counts also follow from a fixed memory. Other preparations distinguish the two responses. The comparison uses a supplied screen, a prepared counter and a specified marker. There is no independent calibration of elapsed time.

Janus Crossing is an experimental relative of [Janus](../janus/README.md), the reference law. The final law remains open. This test concerns a finite classical response. Even an exact prediction of the marker leaves a description by contacts on the screen. No depth, stress, gravity, particle identity or mass follows.

A [field reader](FIELD.md) located 145 of 160 hidden launches from the later signed directions of all 80 homes, with the chart and the prepared difference supplied. Keeping the two ends of each triple preserves the full likelihood with 264 labels. Even the best reader of the 304 possible vector sums has a [strictly lower accuracy ceiling](INFORMATION.md) on the same ideal preparations.

With [both first directions](PAIRED.md), three disjoint groups can each recover the same four possible launches after seven words. Two extra local measurements distinguish them. Each group correctly predicted another group's later comparisons on all 66 fresh releases in the two allowed preparations. The controller writes each comparison from the prepared masks for every draw, so these matches check the recovery and the code.

On [24 ordinary releases](FREE.md) the groups also read counter changes and delivered opening reports. All three groups recovered the same four possibilities on every release without a chosen opening or launch. Assuming a uniform opening failed for every group.

In a [two-receiver test](CONTRAST.md), homes 13 and 16 could recover whether homes 74 and 76 agreed even though their combined books could never tell which author gave which answer. Changing the background made the correlation readable separately. Every difference counter kept its old tick pattern. At home 13 those ticks and a count of angular turns fail a constant-rate comparison.

[Homes 43 and 51](REGION.md) each learned nothing about two launch signs at entry 3. Comparing two bits each recovered both signs on 64 of 64 new releases. Sorting their books by opening signs, with the bin fraction read as a relative area, gives the fourth-power response needed for a [statistical entropy ceiling](RULER.md) at three resolutions. The next area term breaks the common calibration for sufficiently small balls. The sorting and statistical ruler have no established link to proper volume.

[Plan](PLAN.md) · [Repair](law.py) · [Reader](reader.py) · [Receipts](results.json) · [Scorecard](SCORECARD.md)

## 1 · Repair and memory

In [Recall](../janus_recall/README.md) adding a second launch at fixed opening leaves the first response unchanged after subtraction. Its [four-home calculation](../janus_recall/test_source_limit.py) suggests which extra comparison could change this. Use two copies of a signal. Compare them on a group of four homes. Require every extra term to act equally on both copies. A probe that reverses both can now respond to their difference without changing it. The copies, memory and service below are design choices.

At each address on the 20 or 80 home chart, write two successive groups of three [Janus pages](../janus/law.py), one per gateway on each channel. In each group read the product of the three first signs, writing a negative product as 1. Add bits by exclusive or. At the opening make both products the same bit $u$. At the next word, the launch, write products $A_0,B_0$. Ordinary launches use the two indexed draws. For a required initial product turn the first pole if necessary. Let $d=A_0+B_0$.

Use the [delivery rule](../janus_exchange/law.py) on the six pages together. Each home keeps its own words, receives the previous words at all three contacts and forwards first records on first receipt. It writes while new origins arrive. At version $r$ the new origins are precisely the homes at contact distance $r$, by induction on the copies. All homes on each of these charts have the same maximum distance, 5 or 11. Thus everyone writes through that version and receives once more. A home of least unfinished version is ready. Each version uses only earlier ones and its indexed draws, so the order of ready homes cannot change a record. Launch positions 0 through 4 or 10 have products. The final receipt has none.

The contact interface carries shared pages and counted entries. A complete port current, a separate rotating hand and refinement across levels remain open. The local counter below is an additional reading.

To write position $t+1$ take the product at $t-1$, repeating the launch for the missing position. On each contact with equal opening bits add the current disagreement at $t$. Across unequal openings add the parity of the disagreements from 0 through $t-1$. Do this separately for both channels.

**The extra comparison.** Form one group per centre with its three neighbours. Each home in the group receives a contribution from the other three. For every unordered pair $i,j$ of those three and every pair of positions $r,s\ge0$, add

$$
 A_{r,i}B_{s,j}+A_{r,j}B_{s,i}
 \quad\text{at position }r+s+2
$$

to both products. At the first such position the contribution is 1 exactly when the other three pairs of bits are all different. This timing is a choice with a useful constraint. For a bilinear rule, require delaying either input by one to delay the output by one. If two unit pulses give just one contribution after two steps, expansion in pulses gives this sum.

The centre knows all four words one step after the last input. It sends each neighbour's bit in the next word as the relative sign of the two request directions at that gateway. Reverse the second request if needed. The centre's own bit is the sum of those three because every input pair contributes twice across four outputs. At the following step each home combines the three incoming comparisons and its own outgoing ones. This realizes the delay with no access to another home's unreceived records.

Reversing the request preserves the Janus axis weights and signed outgoing direction. For a later required sign $s$ replace the raw first signs $x_i$ by $s x_i x_{i+1}$ cyclically by turning the sampled poles. This keeps the outgoing directions and gives product $s$. For independent fair raw signs each of the four triples with that product has two preimages. This single-page symmetry leaves a joint constraint. The controller and Janus weights are supplied. [Checks](test_crossing.py) include all port reversals and all 256 four-home assignments.

### How much of the joint reading does the controller supply?

**Exactly five binary constraints per later home word.** This is a calculation with ideal independent draws. For a reference distribution $P$ keep the same two input directions, contacts, resets and books. At each word take independent uniform requests and the [Janus pole weights](../janus/MEASUREMENTS.md) in both channels. Omit the product and relative request constraints. Compare complete settled histories. This reference for the calculation is a pair of unconstrained services.

Fix the preceding books and the six unoriented request and pole axes in a word. Opposite directions have equal weights. All twelve raw orientation bits are fair and independent. For a request, a turn reverses its verdict and leaves the next signed direction unchanged. For a pole, a turn reverses the two signs and leaves the verdict unchanged. Thus the six request orientations and six first signs are independent fair bits at fixed axes. The history fixes two required products and three relative request bits. Their common event has probability $2^{-5}$, independent of the history and axes.

The repair produces exactly the conditional distribution on that event. Each paired request keeps its first orientation and sets the second. Within a channel the cyclic products map two raw triples to each permitted triple. Consequently every allowed word has 32 preimages at fixed axes. The [orientation check](test_controller.py) compares the actual operations with conditioning on all 4,096 orientations at two choices of axes. All eight routing patterns can occur at the first opportunity.

For the ordinary opening equality costs one bit per home. Preparing a fixed common opening costs two instead. Preparing both launch products costs two more, while an ordinary launch is free. Turning the first pole to set a product gives the conditional distribution in these cases as well. If the optional reflector acts, its decision uses already received entries, so the count of allowed choices is unchanged.

Let $C$ require the specified constraints at every word. Their probabilities given any compatible prefix are constant. Multiplication in delivery order gives $P(C)=2^{-m}$, with $m$ the sum of those costs. For example $m=80(1+5\cdot10)$ on an ordinary 80-home chart. The repair distribution is $P(\cdot\mid C)$. Every distribution $R$ of books supported on $C$ satisfies, in bits,

$$
 D_{\rm KL}(R\Vert P)=m+D_{\rm KL}(R\Vert P(\cdot\mid C)).
$$

This proves the unique relative entropy minimum **given this reference and these constraints**. It leaves the choice of both open. In particular the first sign at the third gateway is fixed given the earlier two signs and the required product. The single-page verdict law can survive while the joint instrument changes. This calculation does not derive quantum probabilities or identify a physical entropy change.

## 2a · What the first channel predicts

Use formal power series over the two-element field, truncated at the last available position. The variable $z$ shifts a word by one place. Let $L_0,L_1$ be contact Laplacians on equal and unequal opening bits respectively. For a vector $x$, form the symmetric matrix $M(x)$ by adding $x_k+x_l$ to the entries $ij,ji$ of every pair in a group, with $k,l$ the remaining pair. Leave the diagonal zero. This sums over all centres. Interchanging the two arguments gives $M(x)y=M(y)x$ and $M(x)x=0$ by cancellation. The same identities hold for series with convolution.

Write $D=A+B$. The extra comparison cancels in $D$ and equals $M(A)B=M(D)A$ before its delay. Hence

$$
 K=(1+z^2)I+zL_0+\frac{z^2}{1+z}L_1,\qquad
 KD=(1+z)d,\qquad
 A=T A_0,\qquad T=(1+z)[K+z^2 M(D)]^{-1}.
$$

The repeated launch gives the factor $1+z$. The inverse exists because the constant term is the identity. For fixed $u,d$ the matrix is symmetric at every position, even though its coefficient matrices need not commute. Thus the change due to reversing **both** launch bits at one home is independent of the other first-channel launch bits and equals the reversed experiment. Reversing just one bit changes $d$.

Give the [reader](reader.py) the chart, address and position correspondence, $u$ and a prefix of $A$ from all homes. The known residual $KA+(1+z)A_0=z^2 M(A)D$ is linear in the unknown $d$. Solve by binary elimination. The all-ones vector is invisible because it is constant under the free response and every opposite pair agrees. Abstain unless that is the only ambiguity. One more tie explains the short records. Replacing $d$ by $d+A_0$ adds the free evolution of $A_0$ to $D$. This agrees with $A$ through position 1, so its contribution after the two-place delay vanishes through position 3. A constant $A_0$ hides all differences at every position.

On 16 ordinary 20-home screens the reader abstained in every case through position 2. On 16 ordinary 80-home screens through position 4 it recovered every $d$ up to the common bit. On those screens the next six positions gave **zero misses in 7,680** first-channel products. Omitting the comparison missed 3,896. Holding $D$ fixed at $d$ missed 3,766. Pairing just simultaneous positions with a two-place delay missed 3,828. Giving the reader the second launch bit of home 0 fixed the common sign. It then predicted all 14,064 remaining second-channel products. These are exact checks of delivered products on the listed bookings. The repetitions and positions are dependent.

## 2b · Reverse the probe

Use one paired launch per address with first product negative only there. Read $T_1,T_2$ at the receivers. Two neighbours $i,j$ of home $h$ have a unique two-contact path via $h$ on these charts. If $b$ is its third neighbour, then

$$
 T_2[j,i]+T_1[j,h]T_1[h,i]=d_h+d_b .
$$

Indeed $T_1=I+L_0$ and $T_2=I+L_0 T_1+L_1+M(d)$. There is no direct contact between $i,j$ and only the group at $h$ contains both. The connected chart therefore gives $d$ up to one bit. These first two matrices also determine the entire fixed alternative with immediate matrix $L$ and a matrix $N$ acting on the sum of earlier inputs. They force $L=T_1+I$ and $N=T_2+I+LT_1$. This gives exactly the frozen comparison above. More general linear memory remains possible.

For each chart use one difference at home 0 with equal openings, then the first ordinary opening and difference. Predict the higher address's release at the lower address from the reverse, counting every position after launch. Every reverse prediction agreed. The simultaneous rule breaks reciprocity. The fixed memory fits through position 2 by construction.

| Homes | Preparation | Reverse checks | Active | Simultaneous disagreements | Later products | Fixed misses | Crossing misses |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | Single | 760 | 288 | 138 | 800 | 168 | 0 |
| 20 | Ordinary pattern | 760 | 210 | 162 | 800 | 220 | 0 |
| 80 | Single | 31,600 | 8,409 | 6,854 | 51,200 | 7,942 | 0 |
| 80 | Ordinary pattern | 31,600 | 8,128 | 7,876 | 51,200 | 13,632 | 0 |

For the three pairs of neighbours of 0, the first negative product without a difference arrived at position 2 for every pair. Adding the single difference gave 3, 3, 3 on 20 homes and 5, 3, 5 on 80 homes in chart order. The contact graph was unchanged.

## 2a · A counter at one home

The [counter](clock.py) adds one whenever a home's own $D$ changes. Count a change at the arrival word inclusively. No algorithm reads the scheduler. For equal openings on 80 homes put $L=I+\text{adjacency}$. Then $D_{t+1}=D_{t-1}+L D_t$ with $D_{-1}=d$. The [finite check](test_clock.py) evaluates the following linear identities on all 80 unit vectors and hence on every launch.

* For $Q=I+L+L^2+L^4+L^7$, $L^2Q=0$. Write $F=Qd$ and $W=LF$. The projected readings start $F,F+W,F+W,F$. Where $W$ vanishes this gives a silent counter.
* A home obtains these four readings from its own 11 difference bits. Sum the samples at offsets $0,\pm2,\pm3,\pm4,\pm5,\pm7$ around each output position, reflecting $D_{-1-i}=D_i$ at the start. Substitution of the recurrence gives $Q D_t$. This is retrospective with a seven-entry lag.
* At a single home the sums of positions $0,1,2,4,5,7,8$ and $0,1,8$ predict positions 9 and 10 respectively. This further check was added after the runs. All 1,280 predictions agreed on eight equal-opening screens with ordinary launches. The projected counter changed at 32, 46, 40, 34, 36, 40, 40 and 38 homes. On the 16 ordinary screens the same predictor missed 1,276 of 2,560 bits.

For a direct counter mark the 20 central children, addresses congruent to 3 modulo 4. Every home and its three neighbours include exactly one mark. Thus $Ld$ is all ones and $L^2d=0$. Even requiring just one initial change at every home needs at least 20 marks since each mark enters only four comparisons. The direct changes occur at positions 1, 3, 5, 7 and 9. Paired probes and paired replies leave $D$ unchanged. This separates these counts from the probe. It does not show that they measure equal intervals of proper time.

### Can other homes recover the missing counter?

**2a and 2b.** In this later analysis erase one home's entire difference trace, including its launch. Do not read copies of its products. Keep the opening comparisons. Give the [reader](recovery.py) only difference readings authored by other homes, on the supplied contacts. The test removes data from the reader after settlement. It does not remove a home from the repair.

With equal openings on 80 homes even the opening comparisons can be omitted once equality is given. Use the first nine difference bits at each of the three neighbours. At the erased home the local equation is

$$
 x_{t+1}=x_{t-1}+x_t+\sum_{j\sim h}D_{t,j},\qquad x_{-1}=x_0.
$$

Try a zero launch. A wrong guess adds the repeating pattern $1,0,1$ starting at position 0. This violates the position 9 identity by one bit, so the residual gives the launch. Correct the prefix and use the two predictions above. The tests recover **all 7,040 hidden bits** on the eight equal-opening screens. The [basis check](test_recovery.py) covers every launch. The same check applies to both endpoints of every active four-pair trial below.

Two neighbours cannot guarantee this. For each of 240 choices, subtract the rank of the two complete traces as functions of the launch from the rank after adjoining the target trace. Even with all eleven readings of both neighbours, seven bits remain free in 120 choices and nine in the other 120.

**Ordinary openings.** The equal-opening shortcut missed 6,802 of 14,080 bits on the ordinary 80-home screens. A local comparison fixes this. Choose any one neighbour $j$ and read its first equation containing the erased launch.

* With equal opening bits across that contact use position 1 at $j$. For each of its other immediate contacts add the disagreement at launch to that reading. The result is the missing launch because the launch at $j$ occurs twice.
* With unequal opening bits use position 2 at $j$. For each other contact add the disagreement at position 1 if immediate or at launch if stored. Again the result is the missing launch.

This needs at most one bit from each of two homes beyond $j$. Given the launch, run the scalar recurrence at the erased home with only its three neighbours' difference prefixes. All three choices of $j$ agreed and gave **all 15,680 bits** on the 32 ordinary screens, including the small screens where the first-channel inference abstains.

For the 1,280 erasures on ordinary 80-home screens, give the reader the opening pattern and all eleven readings of the three neighbours. Count additional individual difference bits at distance two. In 472 cases none were needed, in 682 one was necessary and sufficient, and in 126 two were necessary and sufficient. Reduce the missing launch row and the possible extra rows modulo the span of the given readings. A zero residual needs no extra reading. An equal extra residual suffices. Otherwise each single candidate leaves a pair of launch patterns with equal given data and distinct targets. The two-contact construction gives the upper bound. An independent check eliminates changes of the launch directly on the first opening pattern. The bounds concern individual bits. A supplied parity can combine two of them.

This is classical recovery of a recorded counter. It supplies neither an independent instrument nor quantum error correction.

## Which home changes the arrival?

**2a and 2b.** The [follow-ups](PLAN.md) were chosen by calculation before their releases. Use fresh draws for each trial, equal openings and the central marks above. The apparatus varies the launch difference at the named addresses. The actual probe changes both products at a sender, starting from a quiet first channel. For these products and comparisons the equations give exact predictions regardless of the draws. The tests have one-entry resolution. The chart and correspondence of the launches are supplied.

**A product can respond late.** Between 0 and 35 the receiving home first wrote a negative first product on tick four. Changing nine other launch differences as listed in the plan moved this to tick three both ways. Both terminals and their neighbours retained every counter bit. The frozen calculation predicted positions 8 and 9 against 8 and 6 observed. With no interaction it predicted 5 twice.

Between 0 and 1 let the receiver reverse both products once in the word **after** its first negative product at position $f$. Compare the sender's active and passive books. For receiver $j$ the additional response is $z^{f+1} T e_j/(1+z)$ because the new pulse enters once. By symmetry its first changed product back at the sender occurs at $2f+1$. With neither or both of 9 and 21 toggled the counters at both ends agreed throughout. The return moved from position 9 to 7, or five changes to four. Changing only one mark altered a counter. The [receipts](results.json) retain the separate interventions and both directions, repeated with fresh draws.

**An earlier detector removes this effect.** The [incoming reader](arrival.py) reads the first product in each received word and, after launch, the three relative questions. The quiet code is all zeros. This compares a specified code. With fresh draws raw signs can differ even on quiet trials. At 0 and 1 the first nonzero input was at position 2 in both source conditions. A paired reply in that same entry returned a changed input to the sender at position 4, tick two. Waiting one entry gave position 5, tick three. The earlier product result alone could therefore measure the choice of detector.

**A change persists in the incoming code.** At 0 and 29 compare the first nonzero input with the four masks in [plan order](PLAN.md). Compare the entire received code with the frozen calculation. It substitutes $D_t=d$ in the additional comparisons. Counts below are for each named receiver. A ring includes both endpoints and their neighbours to the indicated contact depth. Every difference bit in those rings agreed with the original preparation.

| Mask index | Rings checked | First input both ways | Counter | Frozen first input from 0, from 29 | Frozen bit errors from 0, from 29 |
| --- | ---: | ---: | ---: | --- | --- |
| 0 | 2 | 9 | 5 | 9, 9 | 0, 0 |
| 1 | 2 | 6 | 3 | 6, 6 | 0, 0 |
| 2 | 2 | 6 | 3 | 6, 6 | 6, 6 |
| 3 | 1 | 7 | 4 | 8, 9 | 24, 15 |

The first two preparations leave the responses tied. The third needs more than the first marker to separate them. Counting at the receiver uses the prepared launch position as origin. This one-way comparison cannot establish synchronization.

## 2b · Compare four round trips on the sender's own counter

At fixed difference the incoming code is linear in the paired launch. Indeed, expand the three comparisons with $B=A+D$. The terms with two copies of $A$ cancel. Let $R_{ij}$ be the series of incoming codes at $i$ for a paired release at $j$, padding the launch with zero comparison bits. If $j$ replies to the probe from $i$ at position $f$ with a wait of $w$ entries, the extra code at $i$ is

$$
 \frac{z^{f+w}}{1+z} R_{ij}.
$$

Here $f$ is the first marked arrival at $j$. Thus the first return position is the sum of the two directional first positions plus the wait. The directions themselves need not agree. The [test](echo.py) checks the entire extra code against the reverse prediction, exchanges roles and tries both immediate and delayed service. For each launch the sender's record in the active release is compared with its record in a separate passive release. The incoming code of a preparation is the same for every draw, so the two releases need no shared draws. No home holds both records. A final receipt at position 11 gives a packet position only.

For senders $a,b$ and reflectors $i,j$, let $s_{ai}$ be the change in the sender's counted return after changing the marks. If it comes from adding one number per sender and one per reflector, then $s_{ai}-s_{aj}-s_{bi}+s_{bj}=0$. This cancellation assumes additive shifts in the **recorded counts**. It need not survive rounding of a continuous quantity.

| Toggled homes | Senders | Reflectors | Before, in row order | After | Contrast |
| --- | --- | --- | --- | --- | ---: |
| 20 and 22 | 3, 23 | 21, 0 | 5, 1, 1, 5 | 4, 1, 1, 5 | −1 |
| 12 and 36 | 3, 11 | 10, 1 | 5, 1, 1, 5 | 5, 1, 1, 5 | 0 |

All four terminals retained their entire difference records in each comparison. The first experiment excludes the stated additive explanation. A fixed memory still reproduces those return positions. In the second experiment the two long returns moved from position 10 to 9, both on tick five. The frozen calculation instead predicts 11. Waiting an extra entry shifted each return by one position. This control shows exactly which distinction the tick count loses.

The counter is part of the launch response and can change with the preparation. It supplies neither an independent time standard nor the [modular flow](../../candidate_laws/FRAME.md#the-observer-interface) of a ball. A metric remains open. Testing a source explanation needs an independent source reading, a relation to stress and a prediction that distinguishes the geometry from the screen response.

## Replay

The [receipts](results.json) give the first seed, count, SHA-256 of concatenated authored page bytes and SHA-256 over the sequence of book digests for each batch. The [plan](PLAN.md) fixes the order. Increase the seed by one per settlement. For version $r$ and channel $c=0,1$ add $100000(2r+c)$ for the indexed Janus draws. A prepared pair of masks, opening and reflector setting are part of the apparatus. Address bits start at zero.

~~~sh
python -B -m model.candidate_laws.janus_crossing.trial
python -B -m pytest -q -W error --confcutdir=model/archived_laws model/archived_laws/janus_crossing
node model/archived_laws/janus_crossing/collider.mjs "$LDC/docs/kernel"
~~~

The [Collider driver](collider.mjs) expands a determinant of sign differences instead of the six terms of the extra comparison. The [pinned kernel](https://github.com/muellerberndt/large-defect-collider/tree/dbdd6930eba53271a0022056ac61b8a697fa128b/docs/kernel) executes each group of three and checks the corresponding receipts. The driver checks the authored streams of all 442 initial settlements, the [160 field releases](field.json), the [70 paired tests](paired.json) and the [24 ordinary releases](free.json) by batch. It also checks the [two-receiver experiment](contrast.json) and the [64 new comparisons](region.json). [Python](trial.py) checks outer delivery and the complete books. The two programs share the booking and screen specifications.

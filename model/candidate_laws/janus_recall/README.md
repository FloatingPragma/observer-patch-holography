# Can the other observers recover a missing response?

**Yes, for one absent observer in the Janus Recall experiment.** Give the others two early readings of each other's signals, including their own returns. Withhold the contact map, all data from one receiver and every release by that same observer. The others recover which pairs can talk directly, which of those pairs use memory and every later product of first signs. Two missing names can remain indistinguishable. At fixed opening an additional launch cannot change the probe's propagation in this channel.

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

The constant term of the matrix is the identity. The formal inverse exists and is symmetric since the matrix is symmetric. Thus every $T_t$ is symmetric even when the two contact operators fail to commute. This predicts the product at home $b$ after a launch at $a$ from the product at $a$ after the reverse launch. The other page signs may differ.

- On 20 homes, 760 withheld readings including 238 active responses all matched. The first ordinary prefix left the contact choices ambiguous.
- On 80 homes, 31,600 withheld readings including 6,395 active responses all matched. The contact choices recovered from the ordinary prefix also predicted all 63,200 directed off-site products. Immediate response everywhere missed 16,922. Swapping contact types missed 13,852.
- With only home 0 marked, the four receivers 12, 17, 16 and 14 each registered both neighbouring launches in this list before full coverage. The strict cycle found in the [Carry comparison](../janus_carry/README.md#a-test-that-uses-only-order) disappears on these four releases.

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

The off-diagonal entries identify every contact and its type for a simple graph in this model. The same operators predict all later products for any launch with that opening. The [tests](test_erasure.py) also compare the decoder with direct product trajectories on every simple four-home graph and every opening up to a common reversal.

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

## Replay

The [receipts](results.json) give starting seed, count, SHA-256 of authored page streams and SHA-256 over the sequence of book digests. Addresses run from zero to one below the home count. The seed increases by one after the listed number of repetitions. Only the matched calculation repeats each seed twice. Each word adds 100,000 to the seed for its [indexed draws](../janus/law.py).

~~~sh
python -B -m model.candidate_laws.janus_recall.trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_recall
node model/candidate_laws/janus_recall/collider.mjs "$LDC/docs/kernel"
~~~

The [Collider driver](collider.mjs) uses cumulative home signs in place of contact states. The [pinned kernel](https://github.com/muellerberndt/large-defect-collider/tree/dbdd6930eba53271a0022056ac61b8a697fa128b/docs/kernel) executes the three pages of each word and checks their receipts. The driver compares all 252 authored page streams by batch. Python checks the full outer delivery through settlement.

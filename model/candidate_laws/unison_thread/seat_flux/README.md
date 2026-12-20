# Where did the double and vacancy go?

**At seal, observer 794 can locate both signs at 916 of 1,034 closes**
using the order of appointments at all homes, the ballots, one shared
count and one local orientation bit. Excluding a tie with zero on
unlike loads raises the count to **980**. The closing meters verify
that extra condition on this settlement. The inferred changes predict
a separate electrical reading in all three intervals. Asking the
electrical meters alone to locate both signs proved much harder.

This is one retrospective study of experimental [Unison Thread](../law.py).
The locations are addresses in the reports. The final law, physical
ranges, 3+1D reconstruction, gravity and particle identification remain open.

[Audit and replay](AUDIT.md) · [Delivery](view/receipt.json) ·
[Measured openings](view/openings.npz) · [Conditional proof](Order.lean)

## 1 · Which records identify the moving sources?

The [ordinary random start L3-1573003](../compass/view/manifest.json)
ran through 1,400 active writes and 183 strict repairs on 1,280 homes.
Observers 0, 1279 and 794 [sealed](../unique_return/view/receipt.json)
at 1448, 1444 and 1443 respectively. They received the same active
reports. Each close uses its origin's write count, with the
[reference interval](../compass/LATE.md) $\pi/(6\log 3)$ per active
write. Aligning equal labels compares protocol events. It supplies
neither simultaneous physical measurements nor a global clock.

At close 366 the [shared count](../unique_return/README.md) gives one
double (+1), one vacancy (−1) and otherwise singles. Each deviation
stays or transfers at a contact with a single. Meeting each other
cancels them, after which every home stays single. The order at write
1400 still contradicts an all-single opening. At 417 the appointment
with 419 preceded 962 despite ballots 67 and 156. This certifies the
pair through close 1399. In fact **each** following list has a ballot
inversion somewhere, so the forward calculation can check survival
at each close using that next list.

### What 794 can infer without the remote transaction words

For close $t$ read the three appointments of every home on write
$t+1$. [Thread's priority rule](../../unison_shuttle/law.py) sorts
edges by decreasing $dC-|d|/2$, with $d$ the lower-address load minus
the higher and $C$ the oriented closing meter. Ties preserve decreasing
peer ballot. The reader knows the rule but withholds the meter values.

1. Two edges among three singles both score zero. If the lower ballot
   goes first, the home or one of those two peers must be exceptional.
   Keep all two-site covers of every such triple, with both sign orders.
2. For each cover, allow arbitrary real scores on edges with unequal
   loads and zero elsewhere. Impose each reported comparison, requiring
   strict descent where a tie would reverse the list. Discard impossible
   systems. A separate calculation also excludes unequal-load scores
   forced to zero.
3. Keep reachable endpoints through the next three appointments per
   home. Allow either split winner. A transfer can continue from the
   new home's next slot. The two signs travel independently in this
   test, so some retained alternatives may be mutually incompatible.
   Going backward also requires a continuation through the last list.
   A unique survivor forces the addresses. Multiple survivors leave
   the question unresolved by this reader.
4. Already at 631 the only unordered possibility is {554, 794}.
   Home 794's last word, 52, says it closed with a double.
   This supplies **one orientation bit** once the anchor is specified.
   It is the sign of a load deviation. No quantum hand reading enters.
   Both home and anchor were chosen from previously examined records.

| Filter on 1,034 closes | Unordered before reachability | Unordered after both directions | Signed with orders alone | Signed with bit, forward | Signed with bit, both directions | Signed with all 794 words, both directions |
|---|---:|---:|---:|---:|---:|---:|
| Inversions | 752 | 882 | 0 | 607 | 879 | 880 |
| Feasible scores, ties allowed | 804 | 916 | 0 | 643 | **916** | 917 |
| Also exclude zero ties on unlike loads | 931 | 980 | 0 | 715 | **980** | 980 |

The sign reversal survives every order-only test. In the forward
calculation the bit first acts at 631. This calculation still uses
the next appointment list from every home. There is no demonstration
that 794 had those reports at that moment. The 916 and 980 counts use
later reports as well. Both retained the actual signed pair at **every**
close when checked against the withheld words, including all ambiguous
cases. [Inversion plan](ORDER_PLAN.md) · [Results](order.json) ·
[One-bit plan](BIT_PLAN.md) · [Results and alternatives](bit.json)

## 2a · Does the reconstructed motion predict another detector?

Use the two endpoint offers at the next opening. Their difference
affects the repair. Their **mean** has separate Gaussian noise of
variance three under the [instrument calibration](../passage/PHASE.md).
This allows a conditional test on the same history. All three
recipients share the same noise realization.

Let $D$ be signed home-edge incidence, positive at the lower address,
$G=(DD^\top)^+$, and $q_t$ the inferred signed pair. Predict the
varying edge signal $D^\top Gq_t$. Subtract each edge's time mean
within the comparison, removing the initial loads and arbitrary static
offsets. The [packet](packet.py) retains the measured divergence of
the opening means, sufficient to score any edge gradient. The fit
uses the edge noise calibration, including correlations after taking
divergence. The measured means come directly from the repair run.

With ties allowed, use every signed singleton of the two-direction,
one-bit test. The last two columns give the gain divided by its
conditional standard error after fitting the other kernel as well.

| Closes | Forced | Graph gain ± one standard error | Graph given chord | Chord given graph |
|---|---:|---:|---:|---:|
| 366–641 | 249 | 1.043 ± 0.082 | 4.08 | −0.27 |
| 642–1059 | 366 | 1.033 ± 0.064 | 4.95 | 0.58 |
| 1060–1399 | 301 | 0.967 ± 0.073 | 4.54 | −0.49 |

Excluding zero ties gives 261, 395 and 324 forced closes with gains
1.046 ± 0.080, 1.041 ± 0.062 and 0.960 ± 0.070. With only forward
reachability and ties allowed the departure and final intervals still
give 0.988 ± 0.066 and 0.978 ± 0.074. The early interval has only
ten forward singletons after orientation. The
[complete comparisons](bit.json) also score uniform averages over
survivors. Those averages are guesses.

### The reverse inference was weaker

* **Blind locations.** The [original plan](PLAN.md) used closes
  642–1059 of the [418-interval return](../unique_return/README.md).
  On 13 blocks of 32, select one fixed signed pair per block from
  alternating openings. Hold out the interleaved half. The final two
  closes stay out of this fit. With initial loads supplied, the
  [estimator](read.py) got **zero exact hits for either sign** across
  208 held closes. Mean errors were 11.97 and 19.80 graph steps.
  Gain was 0.061 ± 0.084. At unit strength it lost to zero by 61.82
  natural log units. [Scores, rotations and fixed-pair control](result.json)
* **Mobile estimates.** The [follow-up](FOLLOWUP.md) carried a
  distribution per sign, alternating training and test openings.
  Three symmetric spreading steps per interval were an assumed
  mobility model in the [decoder](mobile.py). Each interval started
  uniformly. The two outer intervals were reserved for this meter
  comparison on the same previously studied settlement.

| Closes | Held openings | Restart each time, z | Forward, z | Both directions, z | Both directions, exact hits (+, −) |
|---|---:|---:|---:|---:|---:|
| 366–641 | 138 | 0.89 | 1.56 | 4.84 | 0, 4 |
| 642–1059 | 209 | 0.14 | 3.18 | 4.23 | 6, 2 |
| 1060–1399 | 170 | 0.38 | 1.08 | 1.18 | 1, 0 |

Here $z$ tests the varying signal after removing static offsets.
No [mobile reader](mobile.json) reached the planned three standard
errors in **both** outer intervals. A timing test with the two
word-derived paths supplied asks a different question. Across all
418 closes, the double and vacancy each have a varying contribution
after allowing the other an unknown scalar gain (13.02 and 11.13
standard errors). Holding the vacancy at unit gain, the aligned double
beats all 417 cyclic shifts by at least 63.73 natural log units. The
union bound on choosing a shift is $3.57\times10^{-7}$ under the
correctly aligned unit-response Gaussian model. This checks alignment
of supplied paths against the meters. It gives no physical speed.

## 2b · What can the observers agree on?

The three recipients can compare the same reported contact orders,
the same surviving pair and the same electrical predictions on this
domain. The alternative chord kernel uses supplied round-screen
directions, inverse chord length softened by the root mean squared
neighboring chord, and a fitted gain. Its residual contribution after
the graph response is small here. Other depth assignments, smearings
or calibrations remain possible. Agreement on these reports establishes
neither universal causal invariance nor independent radial distances.

The [matched Shuttle control](../SOURCE.md) on **L3-1503001** checks
the structural reason for caution. Neither the hand nor its answer
enters Thread's priority, load or field update. This experiment cannot
select Thread's hand rule over Shuttle's. A distinguishing comparison
would use a recorded quantum outcome to predict a change at another
home after holding the load transfer and appointment order fixed.

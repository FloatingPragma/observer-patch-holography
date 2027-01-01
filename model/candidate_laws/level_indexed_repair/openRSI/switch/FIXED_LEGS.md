# What can a fixed travel time tell 5 and 46?

**2a and 2b · Bounded Level 202, seed 1477, q97.** Observer 5 hears 0, pays 12 and hears back from 12. It does this twice. Which return took longer, measured from the receipt from 0? Even if every directed payment has a known travel time that repeats in both directions across all eight releases, **either interval can be twice the other**. At 46 a second comparison can change independently on the same release.

There is also a constraint on travel itself. If all links except 12–27 take one unit, a common travel time on 12–27 must exceed one. Every value above one works. The constraint uses a change of receiving priority at 27.

## What the observers can check

Use the [eight books of the network](RATIOS.md) after 18's receipt 57. They cover A and B, the original purchase and one unit moved from 46 to 14, with ordinary and reversed priority at 27. Match payments by ordinal on each directed contact. Require strict local order and positive flight from issue to receipt. Assign each link a constant flight duration across all eight trials and both directions. The assignments below are examples in common artificial units. No service position measures time.

On **moved A**, with either priority, compare the following intervals on the respective observers' own books. Both comparisons use the same flight assignment, eight on 12–27 and one everywhere else. Each row allows both columns. All four combinations fit the same records.

| Observer | First interval | Reference interval | Short first interval | Long first interval |
|---|---|---|---|---|
| 5 | 243→244 | 252→253 | 200 versus 400 | 800 versus 400 |
| 46 | 187→188 | 188→190 | 200 versus 400 | 800 versus 400 |

For either row, keeping the other row fixed, **only two dates change**. They belong to the issue and receipt of the payment starting the first interval. Every other event date in every book can stay fixed. In particular, all receipt dates outside the observer in that row stay fixed.

| Starting payment | Sender's preceding entry | Receiver's next entry |
|---|---|---|
| 0 to 5, arriving at 5[243] | 0 pays 3 after hearing 5 at 0[218] | 5 pays 12 |
| 27 to 46, arriving at 46[187] | 27 hears 12 at 27[205] | 46 pays 27 |

In the short example the sender takes 601 units from its preceding entry to the issue and the receiver waits one unit to its next issue. In the long example these waits are 1 and 601. Moving the whole payment earlier preserves its flight. The remainder of the first interval after the receiver's issue lasts 199 in both cases.

**A local distinction.** At 5 or 46 compare the wait from the starting receipt to the very next issue with the reference interval in the first table. The wait is shorter in one assignment and longer in the other. The comparison needs no unit transfer to the sender. An independently calibrated local process able to resolve that ordering would separate the two examples.

**What the marks resolve.** The [original registration][records] records peer marks only at 12 and 27. The [reader][listener] verifies them by directed matches. [Separate passive copies][passive] register 5 with 12 and with 46. On ordinary moved A the mark from 46 advances by four and two over 5's respective windows. The windows enclose zero and one receipts at 46. The replay propagates the credits earned after the cut in each proposed date order. It checks the **3,366 delivered marks** on the eight preparations and repeats the checks for every choice of the two ratios on moved A. Every mark, signed contact and door order survives. These comparisons identify nested events and leave the waits in the examples unresolved.

## Which timing assumptions are being tested?

* The [nine-entry test][advance] predicts the second interval at 5 outlasts the first. The last eight signed contacts match. The ninth from the end is paying 0 at 244 and hearing 0 at 253. The long example violates that prediction while keeping the travel times. This tests the need for the history and clock assumptions in the prediction. The examples impose no price table.
* The [comparison of two waits at 12](../community/flights/README.md) uses transfer of the 12–27 round trip. This sum is 16 throughout the examples. Its transfer alone leaves the two comparisons here free. The additional interval equalities used in that calculation are separate assumptions.
* The [three-clock spread bound](RATIOS.md#two-chains-give-the-lower-bound) concerns extrema across many gaps at 5, 44 and 46. Every assignment here respects the order behind that bound. A large spread somewhere can coexist with either ordering of the specified intervals. Establishing the relation between these comparison dates and each observer's proper time requires a further calibration.

## A constraint on the flights

Take **original A with reversed priority**. Each row lists consecutive issues at one sender and their matched arrivals. Entry indices start at zero after the cut, counting both signs. Brackets indicate receipt numbers on the receiver's own book.

| Sender | Issue indices | First arrival | Second arrival |
|---|---|---|---|
| 12 | 148, 149 | 27[176] | 5[223] |
| 14 | 147, 148 | 5[224] | 31[170] |
| 46 | 145, 146 | 31[171] | 27[174] |

Write $f_{uv}$ for travel from $u$ to $v$. Add the three sender gaps and the three receiver intervals 5[223→224], 31[170→171] and 27[174→176]. Substituting arrival equals launch plus travel cancels every issue date. The sum equals

$$
 f_{12,27}-f_{12,5}+f_{14,5}-f_{14,31}+f_{46,31}-f_{46,27}.
$$

Every term in the original sum of intervals is positive. This sign test uses only the six matched flights. In the stated one-parameter family the expression is $f_{12,27}-1$. There are seven local steps since 27 also hears 44 at 175. Requiring at least a unit per step for the integer example therefore forces $f_{12,27}\ge8$.

The [replay](fixed_legs.py) fits that integer endpoint across **78,080 entries**. It also fits two limiting tables allowing ties. One gives all flights duration one. The other gives only 12–27 duration one and all others zero. Interpolating the first table with the strict example gives every 12–27 duration in $(1,8]$ with strict order. Adding positive multiples of the second table to the strict example gives all larger values. Neither weak table alone is a physical timing. As a control, on the four ordinary-priority trials alone even equal unit flights admit strict order. The lower bound concerns the combined set of detector settings.

## How to construct and check the dates

Give each payment an issue variable $q$. Its issue has date $q$ and its receipt has date $q+f$. An issue to the collector has no matched receipt. Write $o(e)$ for the payment containing entry $e$ and $\ell(e)$ for its offset, zero at issue and the flight duration at receipt. For consecutive entries $e,e'$ in one book require

$$
 q_{o(e')}\ge q_{o(e)}+\ell(e)-\ell(e')+s,
$$

with $s=1$ for the strict example and zero for the limits. Begin at zero and raise $q_{o(e')}$ whenever needed to meet its lower bound. The replay checks every resulting local order and every matched flight directly.

Draw an arrow from $o(e)$ to $o(e')$ for every such pair. Postponing a payment and everything reachable along arrows by the same amount preserves the inequalities. Use $X,Y$ for the endpoints of the first interval in a row and $Z,T$ for the reference. In each case the replay checks that no arrow path returns to the payment at $X$, and the payment at $T$ cannot reach the one at $Z$. At 46, $Y=Z$. The payment at 5's $T$ reaches 46's $X$ with no return path.

1. Postpone the payment at $X$ and all its successors by 600. Both lengths are unchanged.
2. Increase the first length to 200 by postponing the payment at $Y$ and all its successors. Both reference endpoints move together. Increase the reference length to 400 in the same way at $T$. The shifts are nonnegative. Apply these steps at 5 and then at 46.
3. For either long example undo the 600 shift on the starting payment alone. Its predecessors were outside the first shift. Its successors keep that shift. The replay verifies all four choices against the original dependencies.

In fact the two ratios can take **any positive values independently**. To prescribe one ratio, take both desired lengths large enough to exceed the initial lengths, preserving their ratio. Step 2 then suffices. Changes from 5 move all four endpoints at 46 together and those from 46 leave 5's four endpoints alone. The two-date examples give the stronger control of holding every unrelated date fixed when switching between the displayed values.

Run `python3 -IBS fixed_legs.py` here. It uses [ratios.py](ratios.py) and the [archive reader][history]. The records come from the [original books][source], [priority and funding controls][records] and [passive registrations][marks].

[advance]: ../../experiments/tidal_shape/loops/ADVANCE.md
[passive]: ../../experiments/tidal_shape/loops/transfer/README.md#what-the-registered-counts-mean
[marks]: ../../experiments/tidal_shape/loops/transfer/marks.json.gz
[listener]: ../../experiments/tidal_shape/loops/listener.py
[history]: ../../experiments/tidal_shape/loops/history.py
[source]: ../../experiments/tidal_shape/loops/source.json.gz
[records]: ../../experiments/tidal_shape/loops/listener.json.gz

# A third reading rules out fixed delays between the three observers

**2b · Level-indexed repair v0.1.** At its receipt 2,833, observer 32 reads
**835** from observer 781. Fixed delays between these observers and Ada
predict **at most 834**. This is a retrospective test on the same complete
Level 4 settlement as the [26,608 echoes](../../common_readings/dispatch/README.md).
It adds two comparisons of 781's reports at 32. It leaves a fixed flight
time for each individual payment possible. In that account the records
require extra waiting along one set of routes, with a lower bound below.

## Which comparison changes the answer?

Call the observers A (Ada, 0), B (32) and C (781). Keep stock four, seed
1477 and ordinary receiving priority. A stamp is the author's receipt count.
Readers keep the highest stamp they have heard. Trace the first display of
each indicated stamp back through the matched payments, using the stamp
actually delivered. The original eight partners included B and C.
Only the last line of each block asks B about C.

| Block | From | Stamp | Reader | First display at receipt | Stamp one receipt earlier | Payments |
|---|---|---:|---|---:|---:|---:|
| Early | A | 2301 | B | 2089 | 2295 | 14 |
| | B | 2094 | A | 2347 | 2088 | 14 |
| | A | 2349 | B | 2118 | 2343 | 14 |
| | A | 2298 | C | 665 | 2292 | 27 |
| | C | 663 | B | 2119 | 661 | 13 |
| Late | A | 3351 | B | 2827 | 3350 | 26 |
| | B | 2825 | A | 3361 | 2822 | 22 |
| | A | 3359 | B | 2834 | 3357 | 48 |
| | A | 3354 | C | 834 | 3336 | 35 |
| | C | 835 | B | **2833** | 832 | 17 |

Test the following explanation. Allow **any** strictly increasing dates
for each observer in a common comparison. An update shown at the destination
may leave at any time from its author's indicated receipt until just before
the next one. Its departure can differ by destination. It travels for one
fixed duration per ordered pair. The reader displays it at the first receipt
after arrival. Unseen stamps need never leave. This allows both the launch
wait and the wait for the next reading. No reciprocity or triangle inequality
is required.

Write $X_k$ for the date of receipt $k$ on X's book. For a stamp $k$ first
displayed at Y's receipt $j$, the duration $d$ obeys

$$
Y_{j-1}-X_{k+1} < d \le Y_j-X_k .
$$

These are just the launch and display windows. Let $R$ sum the durations
of the first three rows of a block and $S$ the last two. These sums compare
separate reports. They need no unbroken trajectory. With fixed durations
both blocks have the same $R=2d_{AB}+d_{BA}$ and $S=d_{AC}+d_{CB}$.

* **Early.** Subtract the three upper bounds from the two lower bounds.
  $S-R > (A_{2301}-A_{2299})+(A_{2349}-A_{2347})+(B_{2094}-B_{2089}) > 0$.
* **Late.** If B has reached even 835 of C by 2833, the last duration is
  at most $B_{2833}-C_{835}$. This holds even if B sees a newer update first.
  Subtract the two upper bounds from the three lower bounds.
  $R-S > (A_{3354}-A_{3352})+(C_{835}-C_{834}) > 0$.

Thus the first nine rows imply the stated ceiling for the tenth. Only the
sign of each local interval enters. The discrepancy survives every change
of clock units preserving those signs. B's 2118 and 2119 share one intake,
so keep their recorded order. The result concerns this preparation.

**Timing uncertainty.** Let $G$ be the sum of the five positive date
differences on the right of the two bounds. If the durations can vary,
$(S-R)_{\text{early}}-(S-R)_{\text{late}}>G$. Thus at least one of the five
corresponding durations changes by more than $G/5$. At least one of the
ten differs from any proposed fixed values for the directed pairs by more
than $G/10$. Substitute a certified lower bound for $G$ on any specified
calibration. Without such a calibration the signs survive but there is
no numerical floor in seconds.

**One-receipt control.** Move only the final first display to 2834 in the
ten selected windows. Delays of 3 in both directions between A and B, 9
from A to C and 8 from C to B then work. The [check](check.py) supplies
dates and verifies a nonempty launch window for every row. This control
concerns the selected windows alone.

## How much waiting can a common flight time hide?

Now follow the actual paid paths. Each duration runs from the original paid
issue to the final receipt. It obeys the same bounds. Allow a fixed flight
time $f>0$ per payment, plus waiting from receipt to reissue at intermediate
observers. In the early block $R$ contains **42** flights and $S$ only
**40**. For the corresponding sums of intermediate waits,

$$
W_S-W_R > 2f+(A_{2301}-A_{2299})+(A_{2349}-A_{2347})+(B_{2094}-B_{2089}).
$$

In particular **the routes with fewer flights require over two flights'
worth of extra waiting**. No independent time unit is needed for this bound.
The later sums contain 96 and 52 flights respectively. Changed paths and
forwarding times can explain changed durations. The original
[fixed time per payment construction](../../common_readings/dispatch/README.md#what-a-fixed-travel-time-can-still-explain)
remains consistent. Neither a changing geometric range nor gravitational
delay follows from these stamps alone.

Run `python3 -IB check.py` here with NumPy and a C11 compiler. It settles
the sphere, checks the original payment archive digest, reconstructs
the passive counters from the ordered payments and traces the ten paths.
The test was selected after inspecting these records.

[Five enclosed echoes](relay/README.md) raise the early waiting bound
to over twelve flights. [Two journeys in opposite orders](rounds/README.md)
use intake closes to test a fresh opening under both priorities.
At ordinary priority the delay changes even on identical paths.

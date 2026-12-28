# Observer 45 dates a direct acknowledgment on its own clock

On the bounded Level 202 relay preparation, 45 sends the next paid ticket to 66 at credit **1911** and receives a direct payment back at **1912**. This takes **one of 45's own credits** in all eighteen experiments. Funding the responder differently changes its waiting time by two of **66's** credits while leaving 45's interval at one. The two observers can compare the identified tickets without setting their clocks to a common time.

One further genuine transfer sharpens the clock test. On the zero-extra arm, an affine calibration of both observers' journal dates, allowing a window of width w of each local tick, needs **at least half a tick** of width. The argument below uses both books and permits independent clock rates and origins.

## Which events belong to this measurement?

2b · Start from the [four-source relay](../shared/README.md), setting 2 or 11, seed 1500, placement one, stock four, reverse receiver priority. Reproduce the exact compact perimeter books for the truthful, inverted and disabled reporter. After clearance, 45 receives one laboratory unit, as in the previous held probe. It pays 66 on ticket (45, side 0, ordinal 639). At 66's first fresh direct receipt from 45, its next own doors are 43, 95, 45. A prearmed controller may release zero, one or two further units there. It selects the event by the paid receipt on 66's clock. The controller supplies the energy and the protocol. The original repair chooses payees, writes the receipts and propagates the message. [Registered test](PLAN.md) · [Acquisition](echo.py)

| Extra units at 66 | New destinations in its first response | Credit when 66 receives the probe | Credit when 66 pays directly back | Credit when 45 receives the response |
|---:|---|---:|---:|---:|
| 0 | 43 | 1946 | 1948 | 1912 |
| 1 | 43 and 95 | 1946 | 1947 | 1912 |
| 2 | 43, 95 and **45** | 1946 | **1946** | 1912 |

Each row holds on all six source/reporter preparations. The new acknowledgment is ticket (66, side 2, ordinal 651), and it is 45's first receipt after launch. Under full funding it leaves in the very first response batch, on the same credit at which 66 heard the request. The two units of extra power enable the third door in that batch. In the controls that ticket arrives after further local traffic with an independently measured dwell of one or two credits. The shared record identifies 66's chargeable response to the arrival. When more than one unit is available, there is no unique way to identify which unit paid the reply. The direct leg and its occurrence after the gate are known in every arm.

The labels distinguish waiting from transport. In truthful setting 11 the reporter's negative bit is present on the request and every reply. In truthful setting 2 the request carries no reporter bit. The two funded controls return no bit there, but the zero-extra reply contains the negative bit: 66 learned the tag while waiting. The inverted reporter gives the corresponding opposite bit, and the disabled reporter leaves it absent. Treating any returned tag as an untouched copy of the initial request would misidentify this case. [Both clock histories and payloads](books.json.gz) · [Bilateral decoder](check.py)

## Earlier pulses constrain a clock calibration

The authenticated prefix already includes a direct two-leg payment loop without a mounted acknowledgment protocol. The old outward ticket (45,0,638) leaves 45 at 1909 and reaches 66 at 1945. Ticket (66,2,650) leaves 66 at that same credit and reaches 45 at 1910. Both contacts are matched at both ends. They occur in the stated order, and the simulator makes the return payment causally downstream. The first-batch funded instrument above adds a specific local intervention tied to hearing the new request and two explicit power controls.

Between old and new outgoing pulses 45 counts two credits. Between the corresponding arrivals 66 counts one. These are two offset-independent observations. The difference 1946−1911 has no interpretation as a one-way travel duration unless the observers' clock origins, rates and within-credit handling are calibrated.

In the zero-extra arm, suppose each event is assigned exactly the affine date of its printed credit on some common comparison axis. Let a and b be the positive per-credit gains at 45 and 66. Let x be 45's date at 1909 and y be 66's at 1945. Nonnegative delivery times for the old return, new outward and new return would require

    y ≤ x+a,       x+2a ≤ y+b,       y+3b ≤ x+3a.

The first two give a ≤ b. The last two give 2b ≤ a. No choice of positive gains or offsets satisfies both. With one added grant the last inequality has y+2b on the left. It permits only a=b and y=x+a, making those three deliveries instantaneous in this point-date model. [Lean proof](Echo.lean)

## A half-credit lower bound

Give an entry at printed credit c an unknown date in [o+s c, o+s(c+w)], with an independent positive gain s and origin o at each observer. This permits successive entries carrying one printed credit to have different dates. On the zero-extra arm, consider the next outward ticket (45,0,640): after 45 receives the acknowledgment at 1912, it sends 640 at 1914; 66 receives it at 1949, one credit after issuing the acknowledgment at 1948.

* Between the new outward ticket 639 and the returning 651, 66's interval from 1946 to 1948 lies inside 45's interval from 1911 to 1912. Thus (2−w)b ≤ (1+w)a.
* Between the return 651 and the following outward ticket 640, 45's interval from 1912 to 1914 lies inside 66's interval from 1948 to 1949. Thus (2−w)a ≤ (1+w)b.

Multiplying the two inequalities gives **w ≥ 1/2**, independent of clock zeros and gains. At equality a=b and three of the matched flights have zero duration, 639 outward, 651 back and 640 outward. Positive travel on any of those three makes the inequality strict. This is a constraint on the two-clock date convention even before assigning physical distances. [Width and positivity proof](ClockResolution.lean)

The full eighteen two-station projections attain w = 1/2 with ties. One constructive calibration uses equal gains and puts the lower edge of 66's credit 1945 half a tick later than the lower edge of 45's credit 1909. That offset is fitted. Each projection includes both homes' entire post-opening relay and probe entries in local order, plus every direct ticket between them. At any w > 1/2 one can add arbitrarily small increasing positive offsets in a causal ordering of the finite events to make each retained comparison strict. The verifier tests this constructively at w = 0.51. Third-party causal paths outside these two books would impose further constraints. [Two-clock projection replay](phase_windows.py)

The eight-event prefix ending at the first acknowledgment in the zero-extra arm gives only w ≥ 1/5. For those eight events alone dates 0, 6/5, 6/5, 6/5 and 2, 2, 16/5, 16/5 attain that width with weak causal ordering. Including ticket 640 excludes this calibration.

The arrival of one ordinary payment advances its observer's credit. Multiple ordered entries can share that credit. Resolving their distinct event times can change the conclusion. These comparisons do not impose a physical chart on the law. A proper radar distance or a gravitational delay would need a clock standard, causal propagation and turnaround calibrated on the very same material history. The readings give a direct one-clock observable to test such identifications.

## Replay

From this directory run:

~~~sh
python3 -I -S -B check.py
python3 -I -S -B phase_windows.py
python3 -I -B echo.py
~~~

The first command independently pairs both ends using the original opening, pre-probe books and new endpoint histories. The second command tests event phases on both observers' books. The third command requires NumPy and the native compiler. It reacquires all eighteen runs, checks the six original relay openings and compares every decompressed output byte. From the repository's Lean directory run both formal checks.

~~~sh
lake env lean ../model/candidate_laws/level_indexed_repair/experiments/cut_variance/shared_echo/Echo.lean
lake env lean ../model/candidate_laws/level_indexed_repair/experiments/cut_variance/shared_echo/ClockResolution.lean
~~~

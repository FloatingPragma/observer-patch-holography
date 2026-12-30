# Where did the four extra periods go?

Observer 1950 hears the same late answer whether one relay waited four periods, two waited one and three, or three waited one, one and two. **The relays can identify exactly who waited and for how long.** Their ordinary prompt counts also show why adding up their local readings can give a misleading travel time.

### 2a · Read a single returning unit

Take the [sixteen returning guide preparations](../README.md) on bounded Level 202. Each intermediate observer receives the unit from one neighbour, pays another and takes 36 timing marks from the third. The apparatus collects each pilot payment on receipt. Removing only these payments and checking both ends recovers the original unclocked science path. The release, stores, guides, pilot supplies and extra holds are prepared. All dates come from payment books.

During a prompt forwarding the pilot and the science unit arrive in the same receiving service. The [law](../../../../../../../../../../../SPEC.md) writes the two receipts in local priority order. The next eligible visit forwards the unit. Thus the number of pilot marks between the science receipt and the issue is **one if the pilot slot comes later, zero otherwise**. Holding an eligible payment through another complete pilot interval adds one. Subtract the priority contribution to read the additional wait. This needs only the two incoming slot numbers and the positions of the entries in that relay's own book.

For example, on the 48-contact guide through 189 the readings are as follows.

| Receiver setup | Pilot marks summed across 47 prompt relays | Corrected extra periods | Periods at 1950 |
|---|---:|---:|---:|
| Pilot first | 0 | 0 | 24 |
| Ordinary priorities | 20 | 0 | 24 |
| Pilot last | 47 | 0 | 24 |

Holding 417 for two marks raises all three numerical columns by two. Changing priorities leaves 1950 untouched. [Control plan](SERVICE.md) · [192 releases](service.json.gz)

For these uninterrupted supplies, the unit crosses two contacts between successive opportunities of the same lane. Each complete pair advances the launch observer's pilot once. The terminal receipt from 1949 follows the 1945 mark in the registered priority order at 1950. The two endpoints have the same period convention. A held forwarding costs a whole number of pilot intervals, with every later relay shifted by the same number. Hence **the elapsed pilot count at 1950 is half the number of contacts plus the corrected waits**. The service rule proves the correspondence to the measured pilot marks. It supplies no shared clock origin.

**Held test.** The reader receives only the unordered roster of intermediate books. It identifies the pilot by 36 equal incoming slots, reads the one science receipt and issue, and predicts the duration before opening the endpoint book or delay key. It needs neither a prompt run nor a list of receiver priorities. All 192 predictions and every delayed location agree, spanning 52 different delayed relays, both service orders and both collars. In each of 48 groups, three distinct allocations of four marks leave exactly the same new book at 1950. With equal weights on these three choices, 1950 retains log₂ 3 bits of uncertainty about the allocation. The shared relay books leave zero. [Prediction](LOCATE.md) · [Held records](locate.json.gz) · [Reader](relay.py)

This is information about waits on a prepared single-unit trip. A relay can have zero corrected wait even though receipt and issue are strictly ordered. This measurement alone gives no absolute handling time within a period or thermodynamic entropy of a region.

### 2b · Can one work ruler time both experiments?

On [the ordinary train](../../../../../../../../../../collective_current/phase_transport/radiated_phase/crest_clocks/third/on_ticket/phase_window/README.md), F is 62737 and R is 62742. F counts receipts from 63112. R counts receipts from F. Let g be the proposed travel time in F periods per measured work length. Compare equal pilot units first.

* **Tagged transmissions only.** The two requests follow F ticks 8 and 10 and become R ticks 8 and 10. For equal transit d, their midpoint at R falls after 9 + d in F units if R's ninth mark bisects its eighth and tenth. The first reply leaves after that midpoint and reaches F before 10. Thus d < 1/2. The reader checks the full orders in 16 books for weak endpoint dates at 0 and 1/2 and strict dates at 1/4. Interpolation realizes every interior value.
* **A matched local purchase.** The isolated 1950–1947 bond and F–R have equal squared work length 1/2. Assigning all of 1950's single period to two equal legs would put d exactly at the excluded endpoint. Unrestricted 96-grant purchases give 190/288 or 191/288 locally and 193/288 at F–R. The independent [optical difference at 160](../../../joint_calibration/README.md) gives g ≈ 0.613979 and predicts d ≈ 0.502616. This transfer also fails.
* **Rounding test.** Allow a half-period tolerance on each loop total and the optical difference, keeping the tagged bound strict. A common g survives from about 0.601875716 to just below 0.610783918. Eight additional unrestricted purchases on the opposite guides preserve that entire interval. At least one elapsed reading misses by over 0.15218 period throughout. The tolerance is a test convention. These comparisons use the known routes and dates with newly measured lengths. [Plan](PLAN.md) · [Local purchases](bond.json.gz) · [Held prediction](HELD.md) · [Additional surveys](held.json.gz)

### A stricter comparison on the same train

Now require **each ordinary payment** between enrolled stations to take at least g times its purchased length. Reprice all 17 stations on separate copies, matching every earlier 96-grant column and unperturbed book. Between any two dated receipts at F, every ordered chain must fit in the elapsed F periods. Local waits only reduce its budget. No R rate or phase is needed.

| Dates used at F | Payments priced | Upper limits on g across 12 records, rounded |
|---|---|---:|
| 8 and 10 only | All enrolled | 0.305789 to 0.305987 |
| First 20 marks | All enrolled | 0.203771 to 0.203947 |
| Whole book | F–R only | 0.407189 |
| Whole book | Every contact at F | 0.203771 to 0.203947 |
| Whole book | All enrolled | 0.061222 to 0.076547 |

For example, from mark 14 to 15 on the first window, gap two, full train, the matched chain is **F → R → F → 62832 → F → 63112 → F**. F's issue and receipt pairs are entries 82–83, 84–85 and 86–88. The corresponding pairs at the other ends are 80–82, 84–85 and 85–87. The six legs cost more than 4.8 work units. This early comparison already excludes the rounded interval. The tighter whole-book limit assumes F's selected payments continue marking equal intervals through clearance.

The [reader](causal.py) orders the signed entries by local order and matched issue before receipt. It propagates the latest required lower bound from any fixed F date. At a violation it extracts the chain and lowers g to its elapsed marks divided by its total length. A pass with no violation proves feasibility for weak inequalities, since all remaining finite events can be placed before or after the fixed dates as needed. Every smaller positive g leaves room for strict ordering. Integer square root enclosures at 12 decimals bound the two limiting answers within 10⁻¹¹. These are bounds for the stated F dates alone. [Plan](CAUSAL.md) · [Full purchases](contacts.json.gz)

The [first-delivery test](first_receipt/README.md) gives a separate bound using only five payments on which the receiver learns a new bit. It assigns no travel cost to clock payments.

### Could the same handling time fix it?

Extend the [four-leg comparison](../../../../../../../../../../collective_current/phase_transport/radiated_phase/crest_clocks/third/on_ticket/waits/README.md). Let r be the duration of one 1950 pilot period in F units. Let h be the mean time between receipt and the next selected issue on the five intervening stops in the early six-leg chain. Then 4.8g + 5h < 1. If every guide leg takes exactly its g price and its 47 intermediate waits have that same mean, the 24-mark trip through 189 has duration below 39.045g + 47h. Its measured endpoint phases give a lower bound of 23r even without rounding. Thus **r < 47/115**. With the full first window, 20 legs costing more than 16 units fit between 269 and 270. Repeating the comparison for those 19 intervals gives **r < 47/437**.

At equal periods, allowing a separate guide mean, the early bound requires over 15.03 periods of handling on that trip. The full first window requires over 20.60. The relay experiment distinguishes deliberate holds, but its prompt sum can change from 0 to 47 at the same elapsed count. It cannot decide this fraction. A separate comparison must resolve part of a period at the relay or identify a distinct propagation mode. These results do not establish a mass, a physical speed or a gravitational delay.

Run `python3 -IBS read.py`, `python3 -IBS causal.py` and `python3 -IBS relay.py`. In the simulation environment replay `python -IB acquire.py`, `python -IB acquire.py --held`, `python -IB contacts.py`, `python -IB service.py` and `python -IB service.py --locate`.

# What the timing comparison can resolve

**2a and 2b · Level 202, bounded apparatus 1486.** The [three-grant split](SPLIT.md) and the [five-grant intervention](visits/README.md) have different consequences for travel. The split's relative lead is readable from two return times once endpoint waits are removed. Five grants can change the far sponsor's period without changing either corrected leg time.

Use the [same sponsor comparison](../../../../../../../../../../../../../openRSI/switch/transit/intake/dial/radar/inquiry/gateway/README.md). Take $T=6000$ comparison units per working turn, issue spacing $T/3$ and receipts halfway between surrounding issues. Give 40's working issue a lead of $5000+500b-6000s$ over 19's, where $b$ is one for reversed [priority](SPACING.md#when-can-23-tell-the-receipt-priority) and $s$ is one if 19 starts. Priority is recoverable by intake eight at 23. This convention supplies no common clock for the preparation.

## Two trips

Follow both home receipts in turns 125–128 through the far sponsor and back by the first carried reports. Count the latest working dispatch that could have delivered each report, starting at one after the receipt. This uses directed matches in all eight books. Remove the wait to that dispatch at each sponsor. The two legs still include intermediate service. Every latest route here has five payments per leg.

| Intervention and original single | Home turns | Dispatch numbers (home, far) | Two sums of leg durations in units of $T/3$ |
|---|---|---|---|
| Split 2,1 · first | 5, 7 | (1,1), (1,1) | 11, 17 |
| Split 1,2 · first | 7, 8 | (1,3), (2,3) | 11, 11 |
| Split 2,1 · second | 5, 8 | (1,1), (1,3) | 11, 14 |
| Split 1,2 · second | 8, 11 | (1,1), (1,3) | 20, 23 |
| Five grants · either | 7, 8 | (2,2), (3,2) | 11, 11 |

The split inference survives a weaker calibration. Assume each sponsor has regular turns and a fixed receipt phase within a trial. Write $g$ for a far turn in home turns. For a trip lasting $n$ with dispatches $(i,j)$ the corrected sum in home turns is $n-i-gj$ plus the two receipt phases in those units. On subtracting the shorter trip's sum from the longer one's, those phases cancel.

The difference is **2 or 0** when the second stream follows by one intake and **$3-2g$** when it leads by one, regardless of the split weights. Across the 80 split runs, in either direction, the first working issue causally precedes the opposite sponsor's tenth, and that sponsor's 150th precedes the original sponsor's 156th. Hence $140g<155$ and $140/g<155$. The second answer lies strictly between $11/14$ and $37/31$, disjoint from both first answers. This concerns the stated comparison under regular turns. It leaves the physical clock open.

**Five-grant control.** On all 360 five-grant trials, including the later triggers, the difference vanishes for any such fixed phases and rate ratio. Under the midpoint comparison each trip takes 10,000 units from 19 to 40 and 12,000 in reverse under ordinary priority. Under reversed priority these become 9,500 and 12,500. Even the individual leg times agree across the two singles. The 160 separate job trials give the same leg times starting at home turns 141–144.

The relay can finish observing intakes 125–148 before a later period check. Wait for its sponsor's 149th payment. The next issue back reaches that sponsor in turn 149, 150 or 151 on respectively 252, 72 and 36 trials. The far return bits in turns 152–159 have period two for the first single and four for the second. This establishes a contact in time to report. The comparison does not insert a new message into that payment.

## Even timing all arrivals leaves the payment delay open

Run `python3 -IBS intervention.py` here. The [checker](intervention.py) uses the 360 [pulse and registration records](pulse.json.gz), 80 [split records](split.json.gz) 520 [fixed-payment trials including controls](visits/books.json.gz), 160 [job trials](visits/sales.json.gz) and 280 [nine-intake trials](nine.json.gz). These are 1,400 entries, with possible repeats. All admit the common delay range $0<d<T/12$ under the proposed comparison. A working payment from 19 and a direct reply received $T/6$ later require $2d<T/6$.

Here is a stronger ambiguity than separate fits. Give each issue a base date $x$. For a payment to a sponsor the issue date is $x-d$ and the receipt date $x$. For other payments use $x$ and $x+d$. Fix all sponsor dates as above. Within each book require increasing dates. Using the [ordered payment graph](spacing.py), propagate the largest required lower bound for each next base date over both ends of a delay interval. Each inequality is affine, so the same base dates work throughout that interval. The checker verifies weak order over $[0,500]$ and strict order over $[100,200]$. Interpolating the two assignments gives strict order on any closed subinterval of $(0,500)$.

In particular, **100 and 200 fit with every sponsor date and every receipt-to-receipt interval at every worker identical**. All unsponsored arrivals translate by the same amount. The timed side streams and both trips therefore cannot distinguish these two accounts in this construction. A specific extra interval could. For a matched direct reply to a working payment by 19 within that same turn, 8's wait from receiving it to issuing the reply would be $1000-2d$, hence 800 or 600 in these units. That wait needs independent calibration. The delay $d$ could itself include processing.

[Replay in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=same-arrivals)

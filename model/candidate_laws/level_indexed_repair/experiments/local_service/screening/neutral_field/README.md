# Can two donors predict the work recorded by two other observers?

Observer 11 counted **1,480 fewer payments from 0** when a grant of 6,480 units moved from station 3 to station 2. Observer 10 counted **1,480 more from 1**. Both changes were predicted exactly from earlier, smaller grants made at **0 and 1**. The result repeated on two settled Level 0 openings. It measures a reciprocal response between the sources and the recipients of paid work. [Experiment plan](PLAN.md) · [Results and observer clocks](readings.json)

## 2a · Exchanging source and reader

Use the complete Level 0 openings 1879 and 1901, with 38 working stations and one common collector. Each exposure starts from a separate copy of its opening with one resident at each working station. The original calibrations funded either 0 or 1 with 162 units. The two fresh exposures fund either 2 or 3 with 6,480 units. Every new grant runs to clearance under unrestricted native service. Each receiver identifies the issuer by its incoming door and counts payments on its own receipt clock. Every working issue matches the ticket word at its recipient. Each of the six collector doors has an issuer record. The collector keeps no reciprocal book. [Original calibration records](../README.md) · [Fresh native acquisition](acquire.py)

| Observer and counted door | Predicted change, grant moved 3 → 2 | Grant at 3 | Grant at 2 |
| --- | ---: | ---: | ---: |
| 11 counts payments from 0 | −1,480 | 3,440 | 1,960 |
| 10 counts payments from 1 | +1,480 | 1,960 | 3,440 |

The prediction uses the 1879 calibration for both openings. On 1901, observer 11's receipt clock runs from 97 to 7,339 in the first exposure and from 97 to 6,139 in the second. The table counts only the receipts from 0 within those windows. Observer 10 starts at 96 and ends at 6,138 or 7,338. The opening, funded station and dose are experimental controls. No shared elapsed time enters the calculation. [1879 books](books-1879.json.gz) · [1901 books](books-1901.json.gz)

### Why the forecast works

In each of the four large-dose exposures every working station pays an equal integral number of times through each of its three doors. The archived 0 and 1 records establish this at dose 162. The dose for stations 2 and 3 was selected from the roster so that equal per-door issues could be integral. The fresh books check this condition directly.

For a single grant of size $D$ at $s$, write $g_s(u)$ for the issue count on any one door of $u$, divided by $D$, and set the collector value to zero. On a working contact the **net payment in the direction $u$ to $v$** divided by $D$ is $g_s(u)-g_s(v)$. On a collector door it is $g_s(u)$. Local balance is outgoing minus incoming, equal to $D$ at $s$ and zero at every other working station. Thus $L g_s=\delta_s$, where $L$ sums the three differences at each working station with the collector grounded. Since each working contact has the same weight in both directions, $L$ is symmetric. Summing its squared differences shows its kernel is zero because every station connects to the collector. Its inverse therefore satisfies $g_u(s)=g_s(u)$.

For example, when 0 was funded, the observed per-door counts at 2 and 3 were 49 and 86. The held change at 11 when the new grant moves from 3 to 2 is therefore $6480(49-86)/162=-1480$. Observer 1's calibration reverses these numbers for the held reading at 10. No count from the 6,480-unit verification books enters either forecast. [Independent reader](verify.py)

## 2b · Comparing routes and a control that breaks agreement

Subtract the two equally funded preparations, door by door. This gives a signed count with positive divergence at 0 and equal negative divergence at 1; it compares two separate positive funding exposures. On each opening the calibrated difference has zero circulation on all **22 independent circuits** of the complete 60-contact network. The check assigns potentials along a spanning tree and tests the signed residual on every remaining physical contact. The two working routes $2,1,10,15,12,3$ and $2,7,8,5,0,3$ share no edge. Both sum to **−74**. The exchanged full-turn pair at 2 and 3 also has zero circulation on every circuit.

For these records, the measured neutral current uniquely minimizes the sum of squared per-contact counts among real flows carrying the same source difference. To see this, subtract the measured gradient from any competitor. The difference has zero divergence, so its inner product with the measured gradient is zero by summing at each vertex. The competitor's squared norm equals the measured squared norm plus the squared norm of their difference. This proof uses the actual 60 contacts, including every collector door, and the equal weight given to each counted task.

Repeat with one unit at 0 versus one unit at 1 on fresh copies. The divergence is the same on the two openings, and equals the large-dose divergence after division by 162. The two openings nevertheless differ on 19 contacts. On opening 1879, 6 of the 22 circuit sums are nonzero and the two working paths read 0 and +1. On 1901, 20 sums are nonzero and those paths read −2 and +1. These counts distinguish local balance from the stronger full-turn condition that made the predictions possible. [Circuit residuals, paths and squared norms](readings.json)

**OW-20.** The reciprocal signed observable here is work routed between named neighbours, counted in ordinary service payments. Inferring electrical attraction or repulsion requires connecting these counts to work on an independently identified charge. The squared-count minimum supplies neither an energy unit nor a physical range. The distance dependence and the independently determined electric coupling remain open.

Run `python3 -IBS verify.py` here to verify the books and predictions with the standard library. Run `python3 -IB acquire.py` with the law's NumPy dependency and a C compiler to regenerate and check the two fresh archives byte for byte after decompression.

Four independently signed source and probe preparations isolate how much extra work inserting the probe causes. Every one of 108 directed working contacts has the same interaction under probe reversal on one of the two openings. [Signed probe and source-only subtraction](probe/README.md)

Two unfunded witnesses also tested the effect of probe width. With mean contact scale fixed at 3, they counted changes of 20, 36 and 24 on the same incoming doors. [Narrow and mixed source patterns](spatial_response/README.md)

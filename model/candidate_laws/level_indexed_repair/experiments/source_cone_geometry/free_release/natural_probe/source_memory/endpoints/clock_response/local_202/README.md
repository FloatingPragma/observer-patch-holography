# Where did the work enter observer 0’s neighbourhood?

On the ordinary 3,226-triangle Level 202 patch, **20 nearby registers can identify the interior payer and budget** on every tested release, using their before and after paid directions and signed transfers across their boundary. This reading needs no clock count inside the region. With only the inward boundary tickets, 55 registers and the two local receipt counts at 0 and 3 also identify both payers. All registers outside each region continue ordinary service and can send work back.

| Actual purchase on the standard opening | Inward / outward transfers, radius 3 | Four clock readings, directions and inward tickets, radius 3 | Two clock readings, directions and inward tickets, radius 5 |
|---|---:|---|---|
| 17 units at 8 | 86 / 103 | 17 at 8, 51 at 19 or 51 at 21 | 17 at 8 |
| 41 units at 35 | 237 / 278 | 41 at 35 or 41 at 9 | 41 at 35 |
| 41 units at 4, outside both regions | 153 / 153 | Zero inside | Zero inside |
| No purchase | 0 / 0 | Zero inside | Zero inside |

The address numbers are the archived patch’s compact register IDs. The [books](books.json.gz) include their physical triangle and lane. Radius counts reciprocal working doors from observer 0. There are 20 registers within three doors, 55 within five. In the five-door reading, 0 alone still admits two candidates on each nonzero interior release. Removing the measured inward traffic makes every funded trial incompatible with the four-clock calculation. A preceding 13-unit release outside both regions changed the actual boundary counts and preserved the identifications and ambiguities. The external 41-unit purchase and silence both give zero interior work. Their incoming traffic distinguishes them; the meter does not locate or weigh the external payer.

### The reading from two local clocks

For a meter y, give each inside home the mean of its three destinations’ values plus one at y. Give exterior homes value zero *in the calculation*. Denote the result by U. Each full turn of the three paid doors cancels the deviation from the mean; the before and after paid directions give the remaining signed correction R. Each home’s three-grant direction purchase pays three times on its first service. That reading certifies its one resident unit on the cleared copy, since a vacant register would pay only twice and clearance allows at most one resident.

For a sole internal purchase of n at p, the exact number of incoming receipts at y is

    n × (U(p) − 1[p=y]) + sum over exterior→interior receipts of U(receiving home) + R.

For zero inside funding only the last two terms remain. Signed door records verify each inward ticket. The decoder uses only the named clock counts, local directions and the inward boundary term, and tests every inside home and every positive integer amount. The number of inside purchases is restricted to zero or one payer. In particular, zero is eligible on every run regardless of actual preparation. The outward counts shown in the table independently give the total inside funding by subtraction from total outflow. At radius three this total resolves the 17-versus-51 ambiguity. It leaves the two 41-unit locations. [Clock reader](read.py)

### Read the edge of the region instead

Count *which* exterior door receives each outward issue as well. Its inside sender’s number of complete turns then follows by subtracting the known partial turn on that door. For each hypothesized payer let the remaining unknowns be full turns at the other inside homes. At each home, the measured unchanged stock requires incoming work plus local grants to equal outgoing work. This gives the finite matrix with diagonal three and minus one per inside neighbour. Its inverse is unique because each inside home has a path to the boundary. The reader solves the balances exactly in rational arithmetic and requires nonnegative integer turns and the measured outward counts on every boundary link. The source 35 and its competing 9 at radius three now separate. Every trial on both histories and both sizes admits exactly the actual inside source or the unique zero. [Boundary reader](boundary.py)

This identifies injected work on this local source menu. The observers do not obtain a gravitational mass, a unique exterior source or a proper time scale from these measurements. [Registered preparation and controls](PLAN.md)

Run `python3 -IBS read.py` and `python3 -IBS boundary.py` for the independent checks. In the RER simulator environment with python-flint, run `python3 -IB acquire.py` to reproduce the native records and the exact response columns.

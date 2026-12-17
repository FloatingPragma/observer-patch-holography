# Can three senders synchronize the first signals?

**2a · A tour has a preferred order.** On each of the
[two Level 202 junctions](README.md#two-tags-and-one-final-question)
send one single from one tip, through both others and back.
Going one way takes an extra service of the sender. Reversing
the priorities reverses which way is faster. Subtract the
turns recorded by home 1597150785 and the difference vanishes.

**2b · Consequence for the clock.** Clock offsets and
direction-independent delays at the tips cannot explain
this difference on a static reciprocal light path. The
centre's own record accounts for it. Using the first signal
as a light ray without allowing for turns fails here. The
test makes no measurement of gravitational rotation.

[Plan](CIRCUIT_PLAN.md) · [Calculation](circuit.py)
· [Counts](tours.json) · [Independent check](test_circuit.py)

## What is timed?

The launch and deposited fields are those of the echo
experiment above. Use the same three preparations among
vacancies. Let A, B and C name the tips in seat order.
Use each tip as sender. Count from the first service,
requiring an outward transfer there. At each of the two
other tips require a hit and then departure at its next
service. End at the first return to the sender.

Read load on both ends at every service on fresh copies.
A transfer is a one changing to zero and a zero changing
to one, matched by the two ends of the contact. There is
only one mark. At a home the arrival precedes the departure
in that home's own records. Concatenating the transfers
recovers the order of the visits without synchronizing the
tips. Keep the centre's elapsed local records from each
arrival to the next departure. The sender needs only the
difference of its own two service numbers to time the tour.

Use the earliest allowed sequence of transfers. The timing
proof below excludes any earlier arrival. All later tours
and failed launches count as misses. On additional copies
read just the tips, retaining the release correspondence for
ordering these records. Sum over the uninterrupted paths
between tip questions. The first possible return and its
probability agree in both calculations. Reversing the full
priority order is a control on the same contacts.

| Seats | Order from A on the sealed list | Sender services | Sender records | Centre turns | Hits across the corresponding banks |
|---|---|---:|---:|---|---:|
| 7 | A C B A | 6 | 18 | 1, 1, 1 | 1,030,081 to 1,050,306 |
| 7 | A B C A | 7 | 21 | 2, 2, 2 | 128,357 to 131,861 |
| 10 | A C B A | 9 | 27 | 1, 1, 1 | 15,737 to 16,603 |
| 10 | A B C A | 10 | 30 | 2, 2, 2 | 1,943 to 2,150 |

Each range covers the three choices of sender, three charges
and both priority orders grouped by duration. Each of the 72
banks uses $2^{32}$ grouped binomial trials from the calculated
probability with 14 decimal places. Exact binomial intervals
with tail area $.01/144$ and numerical allowance $10^{-11}$
contain the calculated values and exclude zero in every case.
Their simultaneous sampling coverage is at least 99%.

Two additional independent sets of grouped draws give the
return histogram for each bank, once with sharp records
and once with just the tip questions. Each has 13 bins
for sender service zero through twelve, and a final bin
for all other outcomes. The first nonempty bin agrees with
the table in all 144 histograms. Ruling out any earlier
signal uses the order proof. A finite empty bin alone
would give only an upper bound.

## Why the difference survives every choice of origins

On an arm of $k$ contacts call the time from the outer to the
inner service $I_i$ and from inner to outer $O_i$ on a direct
pass. Each adjacent pair serves in a fixed order once per
list of $m=3$ records. The two opposite waits sum to $m$,
so $I_i+O_i=(k-1)m$. Missing a required contact loses an
entire list and no later service can make up that loss.
Extra trips into another arm require a repeated service as
well. The unique fastest route makes every transfer at the
first available opportunity.

For the flight from $i$ to $j$ the total is

$$
 T_{ij}=I_i+C_{ij}+O_j .
$$

At the centre the three contacts serve in cyclic order
C, B, A. The delay $C_{ij}$ is one along that cycle and
two against it. At each intermediate tip the turn costs $m$.
Thus the three legs and two tip turns take
$3(k-1)m+2m+\sum C_{ij}$, giving the table. On a neutral
launch the direct route requires $6k$ hops, each of probability
one half. The slower orientation also requires three stays
of probability one half at the centre. This gives
$2^{-6k}$ and $2^{-6k-3}$. The charged calculations retain
all the oriented electric prices.

In a static reciprocal description each leg has the same
light travel time in either direction in a common stationary
time. Every endpoint is used once for sending and once for
receiving on both tours. Any fixed costs of those operations
and the two tip waits contribute equally. Clock offsets
telescope. Even an unknown common conversion to the sender's
units leaves equality unchanged. This prediction fails by
one service at each sender.

Subtracting $C_{ij}$ gives $I_i+O_j$. Add
$(I_i-O_i)/2$ to each tip's clock. In these coordinates
each corrected leg takes exactly $(k-1)m$. Thus one measured
turn correction suffices to admit a reciprocal description.
The correction does not determine the absolute travel time.
Assigning a common part of each turn to propagation shifts
every leg equally. An independent delay or distance standard
would decide that allocation. The release calibration alone
cannot do so.

Run `python -m "$m.exchange.echo.circuit"` with the
[module prefix](../../README.md#reproduce).

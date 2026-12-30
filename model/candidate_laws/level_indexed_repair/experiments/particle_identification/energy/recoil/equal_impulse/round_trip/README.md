# One target reverses along its own route and returns to its launch clock

A [three-probe reflection](balance/README.md) measures the component of the target reversal that the other two measured impulse directions cannot balance.

On a prepared Level 202 flight, observer **2027** paid 2004 to launch one unit. It received that unit back from 2004 after the unit visited **2011** or, on the longer route, **1994**. Every intervening station paid the same target on the way out and back. A separate clock payment left 2027 before the target and returned to 2027 after it. Both journeys ran by ordinary service after the release. This extends the [two-ended collision timing](../incoming/README.md) to a turnaround whose velocity sign is independent of the bearing between different guides. [Bilateral records](books.json.gz)

### 2a, 2b · What the receiver and guide actually read

On the longer route the target paid its way along 2027 → 2004 → 2011 → 1994 and back. A driver from 1999 had paid 1994 first and was caught at 2037. With the driver absent, the target went to 2037. A separate grant to 1994 bought one job to 2037 and restored the full target reversal without a driver. Presetting the fork's next door gave the same return with the target alone. The two-contact route and corresponding routes from 2026 gave the same result with the long clock. In the two-contact collision from 2026 without the enclosing clock, four shots allowed both assignments at the fork. A returning driver accounts for exactly the same records there. The checker accepts 92 of the 96 return settings for the enrolled target, across 160 shots including controls. [Funding reconstruction](read.py)

The guide itself also gives a changed reading. On disposable copies at 1994 a one-grant bid sent a payment to 2037 before the driver, to 2011 after the driver and to **1999 on its first credit** after the target reversed. Without the probe grant the last two bids failed. Paying the first job locally reproduced both subsequent bid destinations. These independently witnessed changes measure the guide's response on the flight. The instrument prices one job and has no calibrated conversion from its selected door to physical momentum. [Guide bids and controls](guide.json.gz)

### An independently bracketed velocity change

Call the launch A and the turnaround B. In the long-clock shots A sends its independent payment through a twelve-contact loop and receives it back. Both the target's departure and its return lie strictly inside those two book entries in either receipt priority. A separate short reference from 2027 to 2042 and back fits inside the longer target flight when run there. Reversing priority exchanges the arrival order on the shorter target with that inner reference, and on the longer target with an eight-contact outer reference. In a driver-only control the incoming clock work can itself travel down the science route and come back. The opening debit and complete funding history distinguish it. No visit count is taken as elapsed time. [Clock and science acquisitions](acquire.py)

In copies of the long-clock exposures, four stations each donated 384 grants for a return-work survey. The aperture contains the target's route and the driver station. All exterior payees are held. A blank, three paid doors per station, and the incomplete door turns account for each finite-dose response. The corresponding limiting work ruler gives the same length before release and after return for both driver and local funding. [Survey records](ruler.json.gz) · [Instrument and finite-dose correction](../incoming/common_ruler/README.md)

| Target from 2027 | Squared A–B work length, limiting ruler | Minimum change of mean velocity in units of work length per enclosing clock interval |
| --- | ---: | ---: |
| Through 2004 to 2011 | 39/55 | Greater than 3.36830 |
| Through 2004 and 2011 to 1994 | 7/9 | Greater than 3.52766 |

To obtain the bound, fix a stationary chart in which the two stationary endpoints are separated by the measured chord length $L$. Use a common increasing time coordinate whose elapsed span on A's outer clock flight is $P$. Let $s,t>0$ be the outward and return durations. A turnaround delay is allowed. A's recorded enclosure gives $s+t<P$. The projected mean velocities along A→B are $L/s$ and $-L/t$. Their difference in magnitude satisfies

$$
L/s+L/t\ \geq\ 4L/(s+t)\ >\ 4L/P .
$$

The argument uses a single observer's two outer marks. It requires no synchronization at B or equality of the two leg durations. Each clock span is its own unit in the table. Identifying those units between shots, or with seconds, would require a rate comparison.

For a differentiable interpolated track, the mean-value theorem gives an earlier and a later velocity whose projections realize the two mean values, even on a curved route. If the chart is inertial, the target has positive constant rest mass $m$, and $p=m\gamma v$, its signed impulse per unit mass over that subinterval is less than $-4L/P$ along A→B. This follows from the opposite signs and $\gamma\geq1$ on both legs. A Newtonian momentum gives the same inequality. The station records force a reversal of projected motion under the stated kinematic interpretation. They leave the time of momentum transfer, how the guide shares it with the driver, and its size in independent momentum units open. A steered massless signal can also retrace a path. A rest-mass measurement still needs a calibrated source of physical impulse on this preparation.

Run `python3 -IBS read.py` for the independent reader. Run `python3 -IB acquire.py`, `python3 -IB guide.py` and `python3 -IB ruler.py` to reproduce the three archives.

The target saves one grant at every measured handoff and at its final resting place on the same clocked flight. [Paid comparisons and phase bound](../../shared_motion_reading/README.md)

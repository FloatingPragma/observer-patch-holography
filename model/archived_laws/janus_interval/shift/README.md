# Can an observer separate a longer route from a longer wait?

**Yes, on two selected pairs in both directions.** With either of two preparations the same sender sees a reply at position eleven. Its opening comparisons distinguish an immediate response over the longer route from a two-position wait over the shorter one. The receiver can also distinguish every five-bit message in the stated protocol.

This is a contact control for [Janus Interval](../README.md). Janus remains the reference candidate and the final law is open. The rule, the openings, the responding device and the chart are supplied. Positions are local journal indices. Physical length, proper duration and a source of gravity are open.

[Plan](PLAN.md) · [Rule](shift.py) · [Reader](trial.py) · [Calculation](test_shift.py) · [Counts and digests](results.json)

## 1 · Require delivery of every input

The [alternate contact](../alternate/SILENCE.md) can miss four added pulses even when every distant observer compares every entry. Require instead that a contact deliver each disagreement bit in order, at one fixed lag of zero or one position. Require no wait where opening products agree and some wait where they differ. Within these constraints only two operations remain. Read the current bit on an agreeing contact and the preceding bit on a differing one. At the first position use the opening in both cases. Both ends compare the same two reports and can implement this policy from their own books. No scheduling information enters. The [settlement argument](../README.md#1--what-the-homes-do) is unchanged because no later report is needed.

Write $L$ for the binary graph Laplacian and $D$ for the binary Laplacian restricted to contacts whose opening products differ. Write $u_t$ for the prescribed pole reversals, including any reply. The product columns obey

$$
z_{-1}=z_0=x,\qquad
z_{t+1}=z_{t-1}+Lz_t+D(z_t+z_{t-1})+u_{t+1}.
$$

At a delayed contact the same disagreement occurs twice in the current terms and cancels. Its previous value is used instead. For each of the [eight openings](../alternate/PAIRED.md), $k=Lx$ satisfies $Lk=Dk=0$. Hence with no intervention $z_t$ cycles through $x,x+k,x+k,x$ by substitution. All passive angular choices stay fixed at profile $k$ through settlement. This argument makes no assertion about an extension of an observed book.

## 2a · One observer reads a return

Subtract the passive solution at the same opening over the binary field. Because $D$ is fixed, the difference responds linearly to pulses and a shift of the pulse shifts the response up to truncation. Give an agreeing contact cost one and a differing contact cost two. These costs follow from the dependency of the product on an earlier report. They measure no assigned physical distance.

At the first possible position the response to a single pulse is the parity of the number of minimum-cost routes. Indeed every contributing term at a different home crosses a contact at its cost. A term using the same home again spends a positive number of positions without getting closer. Induction in increasing cost therefore sums exactly the contributions along the fastest routes. An even count need not give a detectable response there.

The [calculation](test_shift.py) checks all ten selected pairs in the [plan](PLAN.md), in both directions, on each opening. At each end the home and its three neighbours have constant passive products. The unique fastest route costs $d=4$ if all three direct opening products agree with the home's own, and $d=5$ otherwise. This local classifier is specific to these pairs. The calculation also checks for earlier information. If $r_j$ denotes the route cost from the source to $j$, the receiver sees a neighbour's word no earlier than $r_j+1$ for that neighbour's product change. Its questions could also change through the raw comparison at a neighbour of $j$, giving a bound $r_i+2$. Both bounds are at least $d$ here. The copied openings are unchanged.

Send one pulse at position one. At the far end, the first direct product different from the same neighbour's opening report triggers one pole reversal immediately or after a specified wait $w$. The contact record is available before writing the reply. The return is an additional impulse, so its first effect on the sender's product is at $1+2d+w$. The device is a declared preparation.

The sender needs no reference run to read the response. Relative to its opening product its own sequence without a reply is 011101110111 on these comparisons. This follows by the same recurrence. Learn the first four values, then report the first failure to repeat them. Independently estimate $d$ from the three opening comparisons. Subtract $1+2d$ from a visible return to read the wait. The detector is specific to these preparations and to the one-pulse protocol.

| Route cost | Device | First departure | Trials |
| ---: | --- | ---: | ---: |
| 4 | Disabled | None | 16 |
| 5 | Disabled | None | 16 |
| 4 | Immediate | 9 | 16 |
| 4 | Wait two | 11 | 16 |
| 5 | Immediate | 11 | 16 |
| 5 | Wait two | Beyond the book | 16 |

These are full runs of 66 with 54 and 65 with 53, each in both directions, at seeds 14822000 through 14822007. A missing return leaves the long wait and the disabled device tied for this detector. The reader needs the opening comparison to separate the two visible cases at eleven. The separate audit compares every earlier entry with the device disabled and checks the first direct change at the far end against the passive run. The intervening pulse can change the angular responses. Doubling a difference of positions here does not amount to a proper-time measurement.

## 2b · Can the far end read a different message?

With the reply disabled read the receiver's product relative to its own opening. The calibration is its response to a pulse at position one. The first nonzero bit is at $1+d$. Let the sender choose whether to pulse at each of positions one through five. Each chosen pulse contributes its shifted copy of the calibration. The first difference between two messages therefore reaches the receiver by position $5+d\le10$. The finite reader checks all 32 distinct responses and builds its dictionary from the calibration alone.

The [new releases](results.json) use separate draws at seeds 14823000 through 14823007. Each sends all five pulses. All 32 trials decode correctly. The 136 runs count eight passive controls, 96 single-pulse tests and 32 trains. They do not sample all 32 messages experimentally. The dictionary result uses linearity at fixed opening. It need not survive a change of preparation, a cancellation on multiple paths or an intervention that alters the lag itself.

The earlier loss of information and its repair concern the choice of contact memory. The signal travels through an explicitly designed relay. A physical metric would need independent calibration and predictions beyond these relay comparisons.

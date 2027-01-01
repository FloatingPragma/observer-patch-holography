# W’s 45th return breaks the tie

**2a and 2b · OW-27 calibration · bounded Level 202.** On one
continuing history, W can give its first 44 excursions equal duration
by choosing a positive time for each kind of turn. **Every such fit
makes return 45 longer.** The comparison allows different costs for
the same outgoing link depending on who paid the relay.

[First 24 grants](../../../experiments/source_cone_geometry/free_release/ow26_closure/retained_source/shell_balance/marker_flights/README.md)
· [Six further grants](thirty.json.gz) · [Replay](thirty.py)
· [Exact controls](thirty.csv)

## What W can compare

Use the unmarked AC bank after four exterior sweeps. Give W (ending
788144) one grant at a time, clearing before the next. Both collar
widths 14 and 18 reproduce the archived first 24 unmarked releases
and all 249 new payments. W advances from credit 5 to 50. The 45
excursions use 33 distinct paths. These comparisons were selected
after inspecting the routes.

Write $(j,n)$ for the excursion ending at W's $n$th receipt on
grant $j$. Start at the preceding issue by W. Exclude any wait at
W before that issue. With a single excess unit the paid tickets fix
the entire chain to the receipt. Use the [earlier timing hypothesis](README.md)
within this train. Price a launch by its directed contact and each
internal step by the ordered triple of sender, relay and next payee,
including handling. Use one additive scale and a positive lower
bound $g$ per step. The finite table always has a minimum. Its
physical duration is unknown.

| Sum of excursion durations | Grants and returns | Steps |
|---|---|---:|
| L | (15,1), (18,2), (21,2), (30,6) | 74 |
| R | (21,1), (3,1), (2,2), (14,2) | 20 |

Match each launch and ordered turn in R with a distinct occurrence
in L. **All match.** The remaining 54 terms are internal steps.
Hence $L-R\ge54g$. If $D$ is the longest duration minus the shortest,
$4D\ge54g$. This bypasses the unknown price of the immediate return
through …788049. It uses a different preparation from the earlier
17-grant survey.

Add (10,1), (14,3), (21,4) to L and (7,1), (28,1), (30,1) to R.
All 38 terms on the right cancel from the 98 on the left. If the first
44 durations tie, the **sixth return on grant 30 must exceed that tie
by at least $60g$**. This is a conditional prediction for W's elapsed
interval. The observer has recorded the tickets and their order.

## How much variation in handling restores a tie?

Keep launch costs fixed. Allow the cost of each internal turn to
range over an interval of width at most $d$ between occurrences.
Four launches cancel exactly. The 16 other matches in R can each
lose at most $d$. The sharp minimum is therefore

$$
D_{\min}=\max(0, 13.5g-4d).
$$

The [table](thirty.csv) proves attainability with every flight
lasting $g$ and all other costs assigned to waiting. It gives total
step prices in eighths of $g$ by address suffix or small address.
All launches and unlisted turns cost eight eighths.

* **prefix** gives $166g$ on the first 44 excursions and $226g$ on
  the last, attaining the conditional prediction.
* **full** gives extrema $84.5g$ and $98g$ with repeatable costs.
* **variable** gives base costs. Each duration falls short of
  $91.25g$ by at most $27g/8$ per internal step. Distribute the
  shortfall equally over its internal steps. All 45 now tie.

Interpolate the latter two assignments per occurrence. Their spread
scales linearly because the final times agree. This attains the bound
up to $d=27g/8$, and the tie still works above it. The variable
assignment is a feasibility control fitted to whole paths. No local
rule is claimed for choosing those waits.

The clock readings alone give no upper bound on variation in handling.
Even fixed flight times can account for unequal excursions. A physical
clock calibration, identification of a light signal and a gravitational
origin for a delay remain open.

Run `python3 -IBS thirty.py` for the offline checks or
`python3 -IB thirty.py --native` with simulator dependencies to
repeat both collars.

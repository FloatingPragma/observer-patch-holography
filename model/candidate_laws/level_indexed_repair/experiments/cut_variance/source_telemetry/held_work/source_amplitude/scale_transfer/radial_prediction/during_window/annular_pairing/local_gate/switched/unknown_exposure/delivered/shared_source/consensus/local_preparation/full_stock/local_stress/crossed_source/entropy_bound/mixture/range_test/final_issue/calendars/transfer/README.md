# Two readings of the same seventh echo

On annular placements 10 and 11 after 96 inward launches, 45's seventh request leaves while its credit reads 1971. Its reply arrives at credit 1974 on 10 and 1973 on 11. Observer 66 receives the request at credit 1988 and issues the reply while displaying 1990 in both trials. Which part of 45's extra interval on placement 10 belongs to the return journey?

Two accounts fit every paid contact in both ordinary probe runs. In both accounts **45 and 66 keep exactly the same assigned dates for all their recorded receipt credits**, including across the two placements. Use 45's receipt ticks as the unit and align its actual request issue at 1971¼ and the actual receipt at 66 at 1971¾ on both trials. These issue and arrival dates are choices tested for compatibility. The registered issue at 66 falls between its receipt credits 1990 and 1991. Its position in that interval can differ.

| Account | Placement | Outward duration | Turnaround at 66 | Return duration |
|---|---:|---:|---:|---:|
| Equal travel durations | 10 | ½ | 1¾ | ½ |
| Equal travel durations | 11 | ½ | ¾ | ½ |
| Equal turnarounds | 10 | ½ | ¾ | 1½ |
| Equal turnarounds | 11 | ½ | ¾ | ½ |

On both charts 66's receipt credit 1990 has date 1972⅜ and 1991 has date 1974¼. On placement 10 the equal-travel account places the reply issue at 1973½, and the equal-turnaround account places it at 1972½. On 11 both place it at 1972½. The two alternatives differ by a whole caller tick even with identical mappings of both observers’ receipt credits. Subtracting the converted interval between two receipt ticks answers a different question from dating the outgoing issue between those ticks.

**How we checked the calendars.** Pair all in-domain sends and receipts by the same door, ordinal within the probe and payload, and retain every participant’s local order. On the two arms identify the initial marks and receipt ticks with the same observer and credit at 45 and 66. The resulting order has 50,716 events or initial marks and 67,697 directed edges. Once the specified dates are fixed, assign the other events successively in causal order. The [reader](read.py) verifies a positive time difference of at least 1/811,456 on every edge for each account. The trial calendar for 66 has steps between ¼ and 3 caller units over the 26 enrolled credits. The [witness](witness.json) includes the full calendar. These are possible chart assignments for this experiment.

**A measurement that would distinguish the two accounts.** On placement 10, independently bracket the *actual reply issue* at 66 relative to 45's credit 1973. A bracket wholly before that date selects the earlier of these two proposed issues. A bracket wholly after selects the later. A newly installed witness needs a matched control for its own reporting and any effect on the echo. An additional reading of 66's integer credit at issue gives 1990 in both accounts.

Run `python3 -ISB read.py` to check both accounts against the complete native ordinary probe records already archived for opening 1500.

# Can separate clocks stay within one tick on ordinary traffic?

Level-indexed repair v0.1. The final law remains open. This test asks about comparisons of local counts. Give neither clock a prescribed duration. Use [existing ordinary books](../../../../../../../flight_clocks/contact_clocks/README.md) as a secondary test. For this analysis we consulted the settings and contact lists to choose the clocks and compute the bounds before scoring their entries.

## 2a · What the readers count

Use the four stock-four openings at seed 7481. Each end counts receipts from its own pilot. Between the two ends is one relay. The clocks and relay keep their ordinary doors. Predict the following minimum lengths using the contact lists and the [chart](robust.json.xz). The bound uses no seed or hand. It treats missing neighbours as silent.

| Level | Ends | Relay | Pilots respectively | Ticks |
| --- | --- | ---: | --- | ---: |
| 0 | 0 and 12 | 3 | 11 and 23 | 6 |
| 1 | 0 and 4 | 7 | 17 and 45 | 4 |
| 2 | 0 and 4 | 7 | 65 and 67 | 5 |
| Bounded 202 | 0 and 10 | 3 | 7 and 25 | 149 |

Also use the six-unit Level 202 pair at seed 7453. Predict at least 485 ticks on the same pair of clocks. Check both priority choices. Separately compute a guarantee on the complete Level 202 sphere using physical addresses and collectors. The compact chart cannot stand in for that calculation.

## 2b · What a shared record must respect

For every tick j before the last, predict a chain of matched payments and local entries from tick j at either end to tick j + 1 at the other. Thus neither clock can get two ticks ahead in any ordering consistent with the books. Test this in both directions. Check independently by tracing all dependencies through the three books. Reversing the priorities puts the pilot before the relay. Predict that the direct one-tick chain fails, but a two-tick bound remains. Keep any violations.

Allow unequal and varying passage times and unknown delays. Calculate the resulting interval of possible relative rates if each pilot period is separately constant. Keep that assumption distinct from the unconditional bound on the number of ticks.

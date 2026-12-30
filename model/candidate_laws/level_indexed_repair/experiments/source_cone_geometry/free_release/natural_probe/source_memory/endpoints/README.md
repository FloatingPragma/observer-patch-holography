# How much work moved, and where did it go?

Observers can tell who supplied an unknown deposit, how many units moved and where they finished. They buy each working home's next three directions on separate before and after copies. The decoder receives only the two direction surveys, the measured network of receiving doors and the preparation menu. It sees no intervening flight, source label, grant count, inventory or final deposit price. The result held on complete Level 1 and Level 2 screens. [Blinded comparison and alternatives](PLAN.md) · [Native amount challenges](amounts.json.gz)

For the amount test exactly one unspecified working home starts with a vacancy. Every other working home has one resident unit. The apparatus permits zero to three new units at a single, initially occupied, unknown home. At clearance at most one new unit can be retained, at the vacancy. Others escape from any combination of the six separately identified last working doors. The receiver and each escape door are unknown to the inverse calculation. It allows both repeated exits and the possibility that all the work escapes.

| Complete Level 2, input | Recovered caller | Recovered storage | Last working payment of each escaped unit |
|---|---|---|---|
| 0 | No identifiable caller | None | None |
| 1 | 26 or 268, correctly distinguished on the two respective copies | One at 276 | None |
| 2 | Same two callers, correctly distinguished | One at 276 | 274 door 1 |
| 3 | Same two callers, correctly distinguished | One at 276 | 274 door 1 and 277 door 1 |

On Level 1 the possible working callers included all 158 homes; Level 2 had 638. All **16 exposures** (two levels, two enrolled callers, four grant amounts) gave exactly one complete transfer account on that menu, including silence at zero. The [independent reader](amounts.py) reveals the actual funding and the intervening bilateral tickets only after enumerating the hypotheses. The 2- and 3-unit trials use an ordinary joint clearance. No rule for assigning each individual payment to a particular incoming unit is needed.

## Why the route can disappear from the measurement

Treat each working-to-collector door as a separate terminal channel. For one coordinate assign value one to a chosen channel and zero to the others. Give each working home the mean of its three destinations' values. Every home has a route to collection, so the finite maximum principle fixes these numbers uniquely. The observer can compute the six coordinates from its roster of paid doors alone. The reader verifies every harmonic equation exactly using integer numerators with a common denominator per coordinate. These are weights for reading the register directions. No physical potential, lengths, clock synchronisation or exit probabilities are assumed. [Calibration](calibrate.py) · [Exact coefficients](scores.json.gz)

A payment from u to v contributes h(v)−h(u) in a coordinate. A full turn at u pays all three doors once. Its three contributions sum to zero by the harmonic equation. The remaining zero, one or two contributions start at the initial ready door and end at the final one. Thus the two purchased directions at every payer determine the total for that home. Summing over homes gives the sum over actual endpoints minus the sum over input origins, with multiplicities. Each interior transfer cancels when the physical balances are summed. For a single flight this is also a telescoping sum along the path. [Finite identities](Moment.lean)

For each possible amount and caller the inverse reader subtracts every possible multiset of terminal exits. The residual vector must vanish or coincide with a working home's calibrated vector, according to whether a new unit remained. The exact equality is checked on all six coordinates. This gives a route-independent measurement of the amount of work input on the stated domain. Extending it to larger or distributed inputs would require a fresh identifiability test.

## Check the inferred endpoints on changed routes

In a separate single-grant test, allow every working home as origin and every working home or terminal door as destination. The four original [parked-source formations](../README.md) and eight altered initial histories each gave a unique pair. A prior unassisted payment at another emitter was allowed to clear before preparing the same vacancy. On Level 1 a transfer from 66 to 139 took **623** paid steps on the original opening and **147** after a release at 56. Their six measured totals were exactly equal. On Level 2 the free unit from 268 escaped through 277 door 1 after **1,032, 1,146 or 1,636** payments on three distinct preparations. Again the six readings agreed. Another preparation ended through 273 door 1 and changed the reading. [Signed controls](controls.json.gz) · [Endpoint reader](read.py)

On the four nominal formations, withhold *both* purchased directions at the actual origin and destination. Permit all seven possible changes at each unavailable home (zero or either sign of each single-door score change). The outside surveys alone then leave 8 and 16 candidate pairs on Level 1 (short and extended formation), and 8 and 12 on Level 2. Each possible origin is within one working door of the actual origin, and each destination lies at the actual deposit or one of its neighbours, including an adjacent collector channel. These are the alternatives consistent with the harmonic test. The decoder is told which two homes withheld readings and still tests the full set of origin and destination labels. The whole-survey exact reading and outside-only bounds concern the work transfer. Identifying an active gravitational mass and its predicted effect on a separately calibrated free probe remains open.

Run `python3 -IBS read.py` and `python3 -IBS amounts.py`. The simulator commands `python3 -IB controls.py` and `python3 -IB controls.py --amounts` regenerate the two held archives. With python-flint in the RER environment, `python3 -IB calibrate.py` reproduces the rational scores from the door roster. From the RER Lean project run `lake env lean /path/to/Moment.lean`.

The [held free-probe experiment](held_motion/README.md) uses these same source specimens. Each of the six launchers records its own first return when the flight comes back. Signed reports distinguish travel toward the retained unit from travel away from it.

One [local receipt count and two direction surveys](clock_response/README.md) also recover the payer and the size of eight single-payer purchases with the totals withheld. The [maintained capture](clock_response/retained/README.md) uses the same clock calibration to predict the response at distant homes.

# Can missed rotations reconcile two dials?

**Level-indexed repair v0.1 · 2a · Complete Level 0.** The final law remains open. This test followed the [registered supply change](PRESSURE_PLAN.md). It uses the two readings on one station's own payment book. The issue hand advances one door per issue. The [receipt dial](../../../../SPEC.md) advances one sector per credit. Both have three positions.

## A local obstruction

Take station 33, home 16 lane 1, at $p=6$ on openings 63452 and 63453. Under either priority its book gives these cumulative counts from its local purchase cut. A group closes at the last of consecutive receipts before the next issue.

| Close | Issues | Credits |
|---|---:|---:|
| 6 | 18 | 12 |
| 7 | 21 | 14 |
| 8 | 23 | 16 |

Could these be simultaneous exact phase samples of two freely turning hands, each with a constant rate against the same local duration? Allow unknown starting phases and arbitrary missed full turns, even of either sign. Between samples the lifted phase changes in sectors would be

$$
 (3+3a,2+3b),\qquad (2+3c,2+3d),\qquad a,b,c,d\in\mathbb Z .
$$

Both must be multiples of the same rate vector. Their determinant is 2 modulo 3, so cannot vanish. Unequal durations, a change of time coordinate or extra full turns cannot give two constant rates on those three samples.

[The reader](dials.py) found some consecutive triple with this property in every one of the 912 station windows across 24 pulses. The second check reads the door of the next payment directly and counts receipts modulo three. It subtracts the starting phase and tests all nine possible generators of a line modulo three. Collinear integer vectors are integral multiples of a common primitive direction unless both vanish, so their reductions must lie in one such subgroup. The two tests agree. The windows are dependent and the search over triples was retrospective.

## Why the hands separate

Start after clearance and let $G$ be the grant, recoverable here as final issues minus final receipts for that pulse. After $I$ issues and $C$ receipts the surplus above the resident is $G+C-I$. Hence the relative sector $I-C$ modulo three reads the grant minus the remaining surplus modulo three. On these words each of 59,658 maximal runs of issues has length equal to the smaller of three and the surplus just before it. This is a check on these records. A maximal run of payments need not identify one service visit in general.

Of the consecutive triples, 17,986 have a nonzero determinant modulo three. Each requires at least one issue increment that is not a multiple of three. At 33 the shorter issue run occurs as the surplus runs down. The readings give a local explanation by balance without invoking a slowing clock.

## Scope of the test

The observed hands are counters triggered by different events. Their trigger rules explain all entries exactly. A clock reader might use only one hand or a different comparison altogether. The result excludes the simultaneous exact free phases above. It gives no preferred clock, no measurement of a gravitational change in rate and no positive bound on phase error with unlimited missed turns.

For a finite resolution test suppose the proposed integer lifts each have components of magnitude at most $B$, and every component of each increment has error at most $\epsilon$. Expanding the determinant bounds its change by $4B\epsilon+2\epsilon^2$. A fit would need this to be at least one, since a nonzero integer determinant has magnitude at least one. Selecting $B$ and calibrating phase errors require independent evidence.

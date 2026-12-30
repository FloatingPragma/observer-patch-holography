# Can the same paid flight change its reading with level?

**Yes. On Level 3, 729 of the 19,683 meters normalized at register
0 put the meeting sign at receivers 2 and 133. The other 18,954
give a different distribution on those same payments.** On Level 4,
normalizing at register 12 leaves one meter in this class. It puts
the change at 540 and 517. In both examples letting the payments leave
keeps the original two changes in place on the matching meter.

This comparison uses complete spheres of level-indexed repair v0.1,
placement 1. The final law remains open. The
[Level 202 comparison](README.md) fixes a compact profile on 36 sites.
The small spheres below instead allow support anywhere on lane zero.
There is no assumption of a common energy scale, an age assigned to a
level or the existence of the same particle at two levels.

## 1 · What is forced before release?

Use the [planned double hexagon](LEVEL_PLAN.md). Count oriented guides
with W on lane zero, ten distinct working homes and three working
contacts at each. Prices are in the residues modulo three. Set the
collector and lane one to zero. At each lane-one payer the prices at
the neighbouring lane-zero recipients must sum to zero. These equations
also suffice. Each payment changes the payer's hand term by its own
stock price minus its payee's price. The three changes sum to zero,
so they define a periodic hand term.

| Level | Independent price coordinates | Guides | W always zero | W normalizes but transfer pattern excluded | A choice gives it | Forced at W = +1 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 4 | 0 | 0 | 0 | 0 | 0 |
| 1 | 4 | 102 | 0 | 66 | 36 | 0 |
| 2 | 4 | 798 | 5 | 311 | 482 | 0 |
| 3 | 10 | 3,454 | 0 | 13 | 3,441 | 0 |
| 4 | 1 | 14,164 | 4,642 | 9,190 | 0 | 332 |

The [calculation](prices.py) eliminates the full contact equations
in two orders, once with sparse rows and once with two bit sets per
row. It checks every basis vector against every contact equation. Fixing
a nonzero coordinate W to +1 leaves \(3^{d-1}\) choices in dimension
\(d\). At the proposed meeting A, C and N have each received once
and paid a zero-price neighbour. No signed change there requires all
three prices to vanish. U's equation then forces X to −1. These
conditions suffice for exactly the changes +1 at X and Y. Solving
the extra equations counts the extensions. A guide that merely permits
the pattern gives no independent prediction of it.

## 2a and 2b · Payment records

For each level and each available class with W normalizable, take
the first address tuple in the order W, U, V, Z, X, A, B, C, N, Y.
Give the ten residents the [planned doors](PLAN.md) and W the two
additional units. Start other hands at door zero with no residents.
Repeat with both receiving priorities. The contact calculation covers
all guides. Ordinary service was run on **eight** of them, twice each.

The reader matches payer, recipient and occurrence at both ends of
each payment. Starting with X's two receipts, it includes every earlier
entry from either endpoint until the set stops growing. Each of the
16 runs recovers precisely the twelve forecast payments. The same
procedure verifies the transfers on the excluded guides. There the
signed changes fail the two-station test even though the payments
succeed. At Levels 1 to 3 the reader also evaluates a competing meter
on each chosen matching flight. The calibrated stock price at W is
unchanged. All three competing readings differ.

**What this resolves.** Taking the best matching meter from one sphere
and looking for the same reading on another can hide a change in the
space of allowed measurements. An identification that uses these signs
needs independent calibration or a prediction shared by the admissible
meters. The table counts overlapping placements. It gives no particle
abundance or scaling law.

[Books](levels.json.gz) · [Reader and acquisition](levels.py).
Run `python -IBS levels.py` for the independent contact reconstruction
and book check. Run `python -IB levels.py --native` with NumPy and a
C compiler to check all working sides and repeat the native releases.

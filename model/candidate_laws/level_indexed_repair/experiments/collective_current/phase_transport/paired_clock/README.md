# Two branches, one local clock and a delayed report

**Level-Indexed Repair v0.1.** On a bounded Level 202 patch,
observer 64140 can tell from a returned clock report whether
**one** branch arrived at 65155. With both branches present
the report returns just as early as with neither. Observer
65155 can separate all three cases and predict what 65163
will receive next. A stationary pair repeats nearby on the
same opening.

The [finite calculation](PROOF.md) explains how to prepare
the two repeats. They follow different routes in the ordinary
traffic. The [release calculation](release.py) bounds the
size and timing of a disturbance that could set the stationary
pair in motion without leaving a trace in the signed counts.
At that minimum size the [control](control.py) proves the
push alone would send a branch through the late moving meetings.
The [return comparison](ECHO.md) shows why even a
stable frequency ratio here leaves proper time open. There is
no particle identification or mass measurement. The final law
remains open.

A [second preparation](TRANSFER.md) lets the stationary count
control the travelling count. It uses a different table, anchor
and set of gates. Its drive can supply both moving branches.

A third preparation gives a [closed circuit](CIRCUIT.md). One
observer can date departure and return and read a report from
the other meeting. Its ordinary traffic varies by site.

## 2a · What the receivers can tell

In a local book collect consecutive receipts up to the next
issue. That issue confirms the end of the group. Write 01
when sides 0 and 1 paid, in either order. The clock counts
individual receipts, in credits. Side numbers refer to the
oriented contact chart in the [preparation](acquire.py).

These are the register addresses at rotation zero. The order
of names along a row identifies corresponding apparatus on
two preparations. It does not identify a common physical scale.

| Reader | Chart site | Whole Level 5 | Bounded 202 |
| --- | --- | ---: | ---: |
| Stationary S | (0,−2) | 1931 | 64153 |
| Neighbour H | (−1,−2) | 1946 | 64140 |
| Earlier gate | (5,2) | Outside panel | 62081 |
| M | (2,2) | 2043 | 65155 |
| N | (−1,2) | 1993 | 65163 |
| P | (−4,2) | Outside panel | 65273 |

At S the first group is 2 with neither stationary branch,
1 or 02 with just one, and 01 with both. With both, S and H
each read 01 then 2 repeatedly. At S the last credit of 01
is 2, 5, 8 and so on. In the matched placements with both
branches present, H's report at those readings advances
0, 3, 6 and so on. This gives a repeatable comparison for
the observed cycles. The blank at S also alternates, starting
with 2. Merely seeing an alternation without the opening or
another reader would not identify the pair.

At a moving gate, consider a group beginning on credit c−2
for the tested c=3,9,15. The group has one, two or three
payers for zero, one or two arriving branches. The third case
is 012. In the preparation with both stationary branches
and one complete moving pair, the three moving receivers
on the patch see 012 at the following credits.

| Gate | Credit 3 | Credit 9 | Credit 15 |
| --- | --- | --- | --- |
| M | Yes | No | No |
| N | No | Yes | No |
| P | No | No | Yes |

With three moving pairs M sees all three, N the last two,
P the last one. Staggering the openings supplies this train.
Its spacing cannot independently establish the period of
one moving pair.

## 2b · From one observer's book to another

For each earlier gate predict a group 012 ending at the
next gate's credit c+6 exactly when the first reports one
ending at c. The [reader](read.py) uses the earlier book
alone for this forecast. Then it checks the settings and
traces positive paths by matching the directed payment
ordinals and local order. A path certifies causal access.
It need not be the route of a uniquely identifiable object.

| Opening | Settings | Local groups tested | Positive | Next gate correct | Positive paths |
| --- | ---: | ---: | ---: | ---: | ---: |
| Whole Level 5 | 36 | 144 | 28 | 36/36 | 14/14 |
| Bounded 202 | 301 | 2,709 | 524 | 1,806/1,806 | 435/435 |

The Level 5 comparison uses M to N from credit 3 to 9.
The patch uses both steps in credit and the three consecutive
gate links, including the earlier gate to M. One comparison
per patch setting, N at 3 to P at 9, is empty by construction.
Removing it leaves 1,505 correct forecasts. These are exact
counts on the chosen panel. They include repeated records
and related preparations. No independent sampling or
probability of success on other traffic is implied.

## 1 · How the pairs are prepared

Use the [stripe construction](PROOF.md) in the established
[contact chart](../PLAN.md). At stripe b read column (b+3)
modulo eight from the following table. Each entry gives
first door and first payment count. Start the even lane
with one resident plus that count and the odd lane with
one resident. The ordinary even payments supply the odd
counts.

| Lane | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Even | 01 | 21 | 22 | 01 | 22 | 22 | 11 | 22 |
| Odd | 22 | 11 | 11 | 02 | 02 | 01 | 01 | 02 |

Enable a branch by moving one unit from R to X and advancing
the first door at R and Y by one. The two lowest bits of
the setting q control the stationary branches. The next two
control the first moving launch. The next two pairs of bits
repeat the moving preparation with all first coordinates
increased by three and six respectively.

| Bit | R | Y | X |
| ---: | --- | --- | --- |
| 0 | (1,−1) | (0,−2) | (0,−3) |
| 1 | (−1,−2) | (−2,−3) | (−1,−2) |
| 2 | (4,2) | (3,1) | (2,1) |
| 3 | (5,4) | (4,3) | (3,3) |

All later payments use the ordinary law. Use all 16 settings
on the complete sphere and all 256 on the patch at rotation
zero and ascending priority. The [acquisition](acquire.py)
lists the extra rotations and reversed priorities. It settles
every bank and verifies the recorded prefixes, repeating in
the opposite traversal. The bounded patch uses the two
[window sizes](../../two_remaining/mirror_run.py) 28 and 32.
The regular interior extends 15 contacts at Level 5 and 25 on
the patch. Retain the books through 12 transfers within three
contacts or 18 within seven respectively. These cuts specify
the archive. The detectors only read closed groups. The
opening calculation predicts every retained entry in all
26,269 books. Echoes later than these cuts are checked on
the two bounded settlements separately.

### Reproduce

From this directory use Python 3.11 or later. The first
five commands use only the standard library. The last three
require NumPy and a C11 compiler. Each acquisition compares
the decompressed archive exactly. The readers pin its SHA-256
and the native fingerprints identify the settlements.

```sh
python3 -IBS catalogue.py
python3 -IBS release.py
python3 -IBS control.py
python3 -IBS read.py
python3 -IBS radar.py
python3 -IB acquire.py
python3 -IB radar_run.py
python3 -IB radar_run.py --followup
```

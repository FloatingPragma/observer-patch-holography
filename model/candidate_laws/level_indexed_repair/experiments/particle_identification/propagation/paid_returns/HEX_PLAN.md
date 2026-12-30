# Generate the joint reading from a real collector

**1 · Substrate.** The [first two junctions](JOINT_PLAN.md)
are only six contacts from an absorbing cut. The exterior
bounds separate before all the needed replies. Keep those
trials as controls. Here we use two hexagons around actual
collectors of [level-indexed repair v0.1](../../../../SPEC.md).
The final law remains open.

| Collector home | G | H | X | Y | Junction | W | F |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2709 | 5484 | 5434 | 5497 | 5429 | 5474 | 5479 | 5472 |
| 3480 | 7008 | 2760 | 6921 | 2801 | 2704 | 2711 | 2708 |

We chose these from the geometry and an earlier search
for simultaneous first short payments in the cut. In
each case G and H lose an input to a collector at every
return. With stock four on both lanes, their first lost
jobs go to X and Y respectively when G starts on 0 and
H on 1. They omit the same jobs again on the fourth,
seventh and tenth such returns. The first three omissions
use up the three spare units at X and Y. The fourth can
produce a missing payment to the junction.

**2a · Observer measurements.** Predict which payments
the junction lacks after its own receipt 30 and paying
all three neighbours.

* X is missing exactly if G starts on 0 and X on 0.
* Y is missing exactly if H starts on 1 and Y on 1.

After their respective receipt 33 and finishing three
payments W and F count the replies before the next
issue. The junction's doors pay X, W, Y in order from
door 0. If it starts on 0, W should get two replies
only when both X and Y are missing. If it starts on
2, either omission suffices. If it starts on 1, W
should always get three. W starts on 0 at 5479 and
2 at 2711 so that its last job pays F. Forecast two
at F exactly if W gets two and starts with one unit.
With four units at W expect three at F in all cases.
Use stock four at every other working register. No
grants after opening.

**2b · Shared events.** Check all positive offers and
replies through the three readings in paired records.
Compute bounds on the complete Level 202 sphere with
uncontrolled exterior payments and other first directions.
Try leaving all but the listed directions free. Test
all combinations of first doors at G, H, X, Y and the
junction for both stocks at W. Report any broken bound.

For fresh complete Level 6 runs, use seed 92181 outside
G, H, X, Y, junction and W at the first hexagon. Start
G, H, X, Y, junction and W on 0, 1, 0, 1, 0 and 0, with
one at W. Also test turning G alone to 1, turning H
alone to 2, both turns together and restoring four at
W without turns. At the second hexagon use seed 92182
and the two stocks without turns, with W starting on 2.
Use the normal priority and replay independent work
in reverse. Read the local books before inspecting
the hidden opening.

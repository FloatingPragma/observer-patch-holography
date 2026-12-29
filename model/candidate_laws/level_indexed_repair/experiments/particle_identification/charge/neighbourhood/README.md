# Which ternary stock charge can cross the reversed bond?

**Every grounded ternary stock weight supported within 45 working contacts of the bond 33358346 ↔ 33358363 is zero at both endpoints.** The neighbourhood does admit one nonzero mode. Its 36 charged registers coincide exactly with the independently calibrated source meter. The opposite register lanes give a second, disjoint copy, also zero on the corresponding bond. [Work measurements on this bond](../../../collective_current/signed_source/two_turns/recovery/moving_price/README.md) · [Source calibration](../README.md#why-the-source-reading-survives)

**[Two panels extend this result](panels/README.md).** They read the same residue from disjoint books even with vacancies. Up to 94 working contacts, every function of the settled stocks and doors that survives each exterior grant and clearance is a function of that residue.

## The measured quantity and the finite comparison

**1 and 2a.** The additive stock-and-ready-door classification assigns each extra stock unit at register $u$ a weight $q_u$. The conserved total includes the hand’s change $q_u-q_v$ when $u$ pays $v$. We subtract the common collector weight and work in the group of integers modulo three. Thus the stock weights must satisfy $\sum_{v\sim u} q_v=0$ at every working register. A first-door assay measures the known nonzero mode. The exhaustive weight count below is a finite calculation on those physical contacts. [Classification and hypotheses](../CLASSIFICATION.md) · [Independent certificate](check.py)

Allow a coefficient on every working register within the stated radius of either bond endpoint, taking distance along working edges. Set every exterior coefficient and the common collector weight to zero. Impose the equations at all inside working registers **and all adjacent exterior working registers**, since an exterior observer can still have a charged neighbour. A collector supplies zero stock weight and has no three-door equation. All more distant working equations then hold automatically.

| Radius | Permitted registers | Working exterior rim | Adjacent collector registers | Rank modulo 3 | Independent weights |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 430 | 52 | 2 | 430 | 0 |
| 20 | 657 | 62 | 4 | 657 | 0 |
| 21 | 719 | 67 | 5 | 718 | 1 |
| 40 | 2,510 | 124 | 9 | 2,509 | 1 |
| 45 | 3,163 | 139 | 10 | 3,162 | 1 |

The reader recomputes the Level 202 contact and reciprocal door for every queried side and matches the earlier calibration’s physical rosters. Sparse elimination gives the rank. Back-substitution reconstructs the full nonzero vector, which is then checked against every equation and the independent calibration. It has 18 registers of each sign. Treating any one of the three actual collectors 32677315, 33358365 or 33360935 as an extra equation would eliminate the mode. Exchanging register lanes preserves every contact and collector decision. The two radius-45 balls and their entire working rims are disjoint, so allowing both balls gives dimension two and leaves all four bond endpoints at zero. Larger supports, other finite groups and joint observables have their own tests.

## What can persist along a flight?

For a payment entering a region at $v$, the region’s complete stock-plus-hand reading increases by $q_v$. For a payment leaving toward $v$, it decreases by $q_v$. An internal payment leaves the regional sum fixed. A source reading can therefore cross selected regional boundaries at nonzero value even when its bare stock weight changes between them. At the tested bond, none of the compact ternary modes above supplies a nonzero grounded transfer in either direction.

There is a separate restriction if the bare unit must keep the **same** stock charge under *every* choice of working continuation on this component. Preparing a single surplus and the ready doors along a simple path tests equality of its endpoint weights. All reachable working weights would have one value $c$. Working register 33358366 has two working neighbours and exactly one collector neighbour, 33358365. Its harmonic equation is $3c=2c+q_*$, hence $c=q_*$ in any abelian group. Thus a uniformly carried bare stock weight on this component adds only the common stock count. A prescribed trajectory or a regional reading has a weaker requirement.

Run `python3 -IBS check.py` in this directory with Python 3.11 or later. It uses the standard library, the public neighbour recurrence and the source-meter archive.

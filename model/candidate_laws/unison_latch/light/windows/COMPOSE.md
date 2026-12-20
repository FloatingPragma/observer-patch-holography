# Does a loop read the fastest influence?

**On opening 202612914, homes 57 and 59 distinguish a change of
an earlier appointment in the same write.** Equating this arrival
with prompt detection at either of their loops leads to a
contradiction. The order of sampling gives a way out.

[Selection plan](PATH_PLAN.md) · [Crossed preparations](COMPOSE_PLAN.md) ·
[Receipts](paths.json.gz) · [Extra controls](crossed.json.gz) ·
[Reader](compose.py) · [Data](compose.json) · [Tests](test_compose.py)

## 1 · Follow the load and interrupt it

Select all write-five trials allowing a chain to a contact at
least 41° away between nearest endpoints. Of 32 exchanges, **one**
changes a gain that far away. Reverse the two offers only at 78.
The history through four, all other fifth offers, visit lists
and fifth loop readings agree. No fifth hand sample enters a fifth
gain. These contacts change their transfers in order.

| Contact | Homes | Original word | Changed word | Gain before | Gain after |
| ---: | --- | ---: | ---: | ---: | ---: |
| 78 | 36,39 | 70 | 68 | 0 | −1 |
| 80 | 38,39 | 40 | 52 | 0 | +1 |
| 40 | 38,77 | 40 | 68 | 0 | −1 |
| 44 | 57,77 | 40 | 52 | 0 | +1 |
| 105 | 57,59 | 40 | 68 | 0 | −1 |

Read the four base-three digits as the incoming pair then outgoing
pair, lower numbered home first. The double moves from 36 to 39,
38, 77, 57 and finally 59. Contact 105 has the same local offers.
Its close goes from −0.691309 to −1.759391. Each downstream offer
reversal on its own leaves every gain unchanged. Together with the
reversal at 78, each stops the changed transfers at its own contact
and restores the original close at 105 exactly. Omitting intervening
visits can understate the [communication needed](SCHEDULE.md).

## 2a · First changes seen by the two pairs of homes

Entries are **one-based origin writes**. The zero-based time
used in [the optical comparison](BOUNDS.md) is one less. Match
each hand input by home and write. Shift both opening offers by
±0.001 at the indicated contact. Compare against its own unshifted
preparation, with and without the fifth exchange at 78. The cascade
survives every shift. The opening shifts leave all gains through
five identical to those of their corresponding unshifted preparation.

| Opening | 18 at 78 | 38 at 78 | 28 at 105 | 40 at 105 |
| --- | ---: | ---: | ---: | ---: |
| 4 | 3 | 4 | 6 | 5 |
| 54 | 4 | 4 | 5 | 6 |

The table holds for both signs, both fifth settings, exact stored
differences and thresholds 1e−12 and 1e−10. Some detections move
later at 1e−8. An unpaired observer cannot subtract the shared noise.

## 2b · A test without angles or equal-duration ticks

Assume a common transitive reach relation on these preparations.
Suppose a changed loop means access and an unchanged loop precludes
access by that sample. Place the input to 78 after either fourth
loop there and the effect at 105 by either fifth loop there. Both
earlier pulses can reach both possible inputs. Any route to 28
would carry causal access from 4 to 28 by five. Any route to 40
would do the same from 54 to 40. The table excludes both destinations.
[no_composition](Composition.lean) proves this without a global time.

**Loop silence need not mean causal isolation.** The [actual update](../../law.py)
samples inherited transport for loop five. A changed fifth gain
can affect the close already, then enter loop six. With that later
deadline neither silence excludes a route at the two finer thresholds.
Other possibilities include contact sites away from both loops, lack
of a relay for this signal, or changed causal relations between arms.
These trials establish neither a freely chosen message sent during
a write nor a violation of causal consensus.

## A reserved test of two flat trajectories

The [two fitted motions](MOVING.md) give first times 5 and 7 for
a write-four exchange at 60°. The incidence prediction is 6.
With 24 new exchanges there are 84 candidate detector comparisons.
39 have a possible competing gain by the hit. **All 45 isolated
comparisons give 6**, at all three thresholds. This rejects those
two fixed trajectories. Other motions and a stationary apparatus
with a signal confined to its surface remain possible.

# What do Duet's clocks weigh?

**The observers can locate a stored unit by comparing two crossing
bills. Moving that unit between opposite contacts makes no difference
to their later clocks.** Moving the spendable reserve instead changes
the return times at homes 5 and 19, even though those two start with
the same prices in every run.

| Experiment | What is measured |
|---|---|
| [Four preparations](PREPARE.md) | A cancellation writes one unit on a contact and releases two spare halves. Route those halves independently. |
| [Reversed probes](WEIGH.md) | Two credits locate the unit. An intervening release breaks the calibration. |
| [Emission and return](ECHO.md) | 65,536 free continuations distinguish a delay caused by competing payments from a change in the reply rates. |
| [Two fixed landmarks](LANDMARKS.md) | Across 8,192 consecutive returns on one history, the homes distinguish two recipients without measuring elapsed time. |
| [Electric work](PROFILE.md) | The same visits predict an antipodal dipole profile. A direct cancellation retains additional circulation. |
| [Stationary readings](NESTED.md) | More observers distinguish more of the possible writers. The entropy response per unit decreases for three nested readings. |
| [Same cancellation participants](FIXED.md) | Move one incoming sign and change which distant edge compensates for it. Both cancellation receipts stay fixed. |
| [Boundary contacts](RIM.md) | Even individual edge readings in the later crossing contacts agree on sixteen separating regions. |
| [Gravity hypotheses](THEORY.md) | Under a specified static interpretation, the missing energy, stress and field terms must offset a full unit. |

## 1 · The same energy at every home

Let A be 0–1 and B be 12–13. The first letter marks the site of
cancellation. The second marks where the two spare halves finish.
Count half a unit of energy at each end of the written edge and its
spendable excess at each home. Every load is single at the comparison
mark. The [checker](stationary.py) tests the full twenty-entry totals.

| Opening | Written | Paid | Excess at each A end | Excess at each B end |
|---|---|---|---:|---:|
| AA | A | A | 1 | 0 |
| AB | A | B | ½ | ½ |
| BA | B | A | ½ | ½ |
| BB | B | B | 0 | 1 |

AB and BA agree in total energy **home by home** under this explicit
sharing convention. They predict different returns. Conversely, AA
and BA differ by a full stored unit in any region containing A but
excluding B. Their future tick and payment processes agree in law.
These comparisons refute the sufficiency of the scalar total for
those timings. An identification with the full gravitational stress
would need a separate calibration.

## 2a · What the clocks can distinguish

The ordinary lottery continues after a controlled preparation. In
the return experiment add the same spare half at 5 in every opening.
Start both local clocks on the transfer 5→19. Require the next
payment touching either home to be 19→5 if the half's identity is
to be unambiguous. An intervening payment counts as a miss.

| Paid halves | Uninterrupted returns | Mean ticks at 5 | Predicted ticks at 5 |
|---|---:|---:|---:|
| A | 8,775 of 32,768 | 24.83 ± .26 | 24.8312 |
| B | 10,431 of 32,768 | 27.96 ± .26 | 28.0322 |

The error bars are standard errors across replies. The two questions
are distinct. The time to an identified reply changes, while the
ready probability at a given local price stays fixed. Independent
wait counts test the latter even in the selected sample. The matched
reply is a paid transfer. No identification with light is assumed.

## 2b · How far the inference goes

A static model in which only this measured energy sources a clock
gradient fails the [two-cut check](THEORY.md) for any common finite
flux weights if the clock survey fixes the lapse differences. A
model with stress or supporting forces requires an additional
comparison. Even a pressure cancellation is constrained if all
differential forces can be measured on the [crossings](RIM.md).
A geometry built from earlier histories, a different stress reader
or a direction-sensitive signal may still distinguish the openings.

For OW-19, 26 and 27, an independent identification of proper regions,
total stress, freely falling motion and optical measurements remains
open. The conditional [work and pressure proof](WorkClock.lean) also
gives a test using normalized null directions and clock curvature.
Duet has yet to supply those observations.

At the repository root with the Duet dependencies run

```sh
python -B -m pytest -q model/candidate_laws/duet -k energy_clock
python -B -c 'from model.candidate_laws.duet.openwave import energy_clock; print(energy_clock.checks())'
```

From the Lean directory with the imported modules built run

```sh
lake env lean ../model/candidate_laws/duet/openwave/energy_clock/WorkClock.lean
lake env lean ../model/candidate_laws/duet/openwave/energy_clock/Rim.lean
```

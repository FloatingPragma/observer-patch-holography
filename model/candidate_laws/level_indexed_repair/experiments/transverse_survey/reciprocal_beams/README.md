# When two observers exchange the same pulse train

**2a and 2b · finite detector comparison.** Observers 6 and 9 can have identical total numbers of arrivals at all seven exits across two experiments and still disagree about whether a pulse on a fixed route takes a constant time. The way the two emitters take turns changes the answer. Both experiments use the same source-cleared bank, contacts, payments and number of pulses. The clocks are the two observers' own receipt credits. The operational difference survives arbitrary origins, any positive relative clock rate, and a full credit of timestamp uncertainty. This gives a control for an inferred gravitational delay on these records.

## What 6 and 9 record

An emitter makes three ordinary payments in turn. Exactly one enters the line of working homes 30–15–4–1–2. After each interior receipt, the receiver makes its next ordinary payment. The first exterior receiver keeps the arrival. Each transfer has an issue and a matching receipt. The route 6–1–2–9 and its reverse are called *direct* in this experiment. This names the intervening observers. Their positions and the physical length of that route still require calibration.

Give 6 and 9 432 units apiece and keep one continuous window of records. In one trial 6 completes 144 turns before 9 starts. In the other they alternate turns. The first and last direct tickets in each direction on opening 1502, source placement 0 give these local spans:

| Emitter schedule | Direction | Credits elapsed at 6 | Credits elapsed at 9 | Direct flights |
|---|---|---:|---:|---:|
| Block | 6 to 9 | 60 | 20 | 21 |
| Block | 9 to 6 | 20 | 52 | 13 |
| Alternating | 6 to 9 | 75 | 68 | 20 |
| Alternating | 9 to 6 | 74 | 67 | 12 |

For example, block emissions at 6 on credits 1914 and 1974 arrive on credits 1931 and 1951 at 9. In reverse, emissions at 9 on 1951 and 2003 arrive at 6 on 1976 and 1996. These comparisons use differences on the same observer's books. The two observers can independently choose their clock zeros.

Let one credit at 9 represent `r > 0` credits at 6 in a proposed stationary description. If each direction has a constant flight duration, each pair of spans `(p,q)` must satisfy `p = r q`. Allowing an unknown phase throughout every stamped credit changes this to `|p − r q| ≤ 1 + r`. More generally, if the changes in the two directions' durations have absolute values at most `W`, then for the larger-ratio span `(p,q)` and smaller-ratio span `(u,v)`,

```text
p − 1 − W ≤ r(q + 1)          r(v − 1) ≤ u + 1 + W
W ≥ [(p − 1)(v − 1) − (u + 1)(q + 1)] / (q + v).
```

The block readings therefore force **at least 107/3 credits** of duration change in one direction, in units of observer 6's credit, under any fixed-rate interpretation. For exact stamps the lower bound is 340/9. Across all 32 archived preparations the uncertainty-inclusive floor is 107/3 in 12 histories and 353/10 in 20. This rules out even *separately* constant directional delays.

On every alternating history a common reciprocal duration actually **fits**. An integer construction assigns comparison dates to all 2,976 local events, respects every local and send-before-receipt edge with positive separation, and places every 6 and 9 date in its own clock window. The 32 direct flights in each history all admit duration 1/3 credit at relative gain 11/10. The verifier checks every inequality and ticket on a grid of 1/300 of a 6 credit. This fitting witness was found after the registered first/last test. It is one compatible assignment of finer dates. It supplies neither a unique duration nor an independently measured clock conversion. The [registered clock test](CLOCK_PLAN.md), [reader](read_clocks.py), [integer verifier](clock_witness.py) and [two-ended readings](clock-readings.json) give the full comparison.

In a [follow-up with hidden clocks](return_clocks/README.md), 1 predicts what 4 will receive. On complete spheres a wider panel predicts three receipt counts before the test releases.

## What the seven receivers agree on

First run each emitter separately on a fresh copy of its source-cleared bank. The following entries count landings in 144 inward shots. The row specifies the emitter and the column the receiver. All 32 preparations return this table.

| | 6 | 9 | 11 | 13 | 28 | 47 | 51 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 6 | 63 | 21 | 21 | 24 | 9 | 3 | 3 |
| 9 | 21 | 55 | 55 | 8 | 3 | 1 | 1 |
| 11 | 21 | 55 | 55 | 8 | 3 | 1 | 1 |
| 13 | 24 | 8 | 8 | 64 | 24 | 8 | 8 |
| 28 | 9 | 3 | 3 | 24 | 63 | 21 | 21 |
| 47 | 3 | 1 | 1 | 8 | 21 | 55 | 55 |
| 51 | 3 | 1 | 1 | 8 | 21 | 55 | 55 |

This count follows from conservation at the five working homes. Let `L` have 3 on its diagonal and −1 between adjacent working homes. When each has completed whole turns, its number of payments per door `q_i` obeys `L q = n e_a`, where `a` receives the injected shots and `n` counts them. Outlet `h` receives exactly `q_b` from its adjacent home `b`. Symmetry of `L` proves reciprocity of the counts, and the five equations fix their values uniquely. The least numbers of shots that restore every interior door position are 48 for emitters 6 and 28, 18 for 13, and 144 for the other four. The acquisitions check the door positions and retained balances. The independent ticket reader checks every possible earlier reset. Continuing the same apparatus therefore repeats the counts, while the local credit dates advance.

For an incomplete turn take the harmonic exit probability `h` for a given outlet. Each hop changes this value by a signed amount. Three successive payments from a home have changes that sum to zero. A residual prefix of one or two contributes at most the largest absolute single-hop change there. Summing this bound over homes limits the discrepancy from the corresponding matrix probability times the number of shots. The bounds in arrivals are 61/48 for 6 and 28, 4/3 for 13, and 143/144 for the other four. The [independent reader](read_beams.py) checks every prefix. The [Lean lemmas](Reciprocity.lean) establish the symmetric balance identity, incomplete-turn bound, gain cancellation and uncertainty-inclusive clock inequality.

The opposite ends 9 and 47 each receive one of the other's 144 shots. When home 4 keeps arrivals as an additional catcher, 4 records 18 arrivals from each end and both opposite-end detections disappear. That control runs on both openings at placement 0. For 6 and 9, the separate-emitter surveys each contain 21 through flights. All 21 from 6 are direct. In reverse, 13 are direct, five detour from 1 through 4 and back, and three detour through 4 and 15 before returning. The fractions 1 and 13/21 survive a constant unknown gain per direction. A time-reversed route estimate made from total counts alone would miss a difference that the relays actually record.

The most source-sensitive itinerary on opening 1501 was 13–4–1–4–13, counting 16 arrivals on masks 0–7 and zero on 8–15. The same itinerary on 1502 counts 8 and 16 respectively. The sign reverses. Masks 0 and 3 have equal complete route histograms on both openings. A count sensitive to a source placement here does not yet transfer as a signed focusing meter.

## Which launch does the far receiver identify when one source moves?

Hold three grants fixed and move the fourth grant from home 6 to home 1. After both sources finish clearing, mount the same single-emitter apparatus. Asked only how many signals arrived, each far catcher reports one. Asked which launch it received, the answer changes. On opening 1502, moving this grant changes 47's successful shot from number 60 to 39. Observer 47 issued that shot eight of its own receipt credits earlier relative to mounting its emitter. In reverse, observer 9's successful shot advances from number 142 to 139, one of its own credits earlier. Each receiving observer still registers the arrival on its first new credit. These are differences between matched launch records. They give no difference between clocks at the two ends.

| One switched grant | Earlier successful launch | Earlier in emitter's own credits | Far-end count per period |
|---|---:|---:|---:|
| 47 emits, 9 catches | 21 shots | 8 credits | 1 |
| 9 emits, 47 catches | 3 shots | 1 credit | 1 |

Both shifts have these exact values in every one of eight matched comparisons at each opening. The whole sequence has a stronger finite explanation. From the source receipts, moving the grant advances the five interior door positions just as one mounted pulse from home 1 would. The [finite verifier](phase.py) enumerates all 243 possible interior door settings. Each end driver enters the same set of 144 recurrent settings and cycles through all of them. On **every** recurrent setting, one pulse from home 1 has precisely the same effect on the doors as 21 pulses from home 30, or three from home 2. Once the door positions agree, replaying the same emitter gives the same itinerary for each subsequent pulse. Thus the full period of itineraries rotates by 21 or three places. The after-source comparison, recurrence and every individually matched itinerary are checked against the [ticket evidence](phase-readings.json).

Why 21 and three? Three pulses at one home complete one turn and have the same effect on all doors as one pulse from each interior neighbour. The verifier checks this identity and both orders on every recurrent setting. Number the homes from the 47 end, beginning at 30. In units of the turn induced by one pulse there, the next homes act as 3, then 3×3 − 1 = 8, then 3×8 − 3 = 21. The last of these is home 1. From the 9 end, home 1 is simply the first interior neighbour of home 2, giving three. Matching the source clears to this identity is the measured premise.

This source-switch analysis is a follow-up to the registered aperture survey. The two regions' clock readings and the cleared source are measured on the same preparations. It gives a concrete signal of a source change at an opposite catcher. The shutter abolishes the signal, and the full-period flux has zero response. Inferring time of flight, transverse displacement or focusing from the launch shift would require an independent measurement of those quantities.

## Gravity question still open

The same law delivers two different operational timing verdicts under a change of emitter schedule alone. The matched whole-turn comparison removes sensitivity to a constant exposure gain. The controls identify a remaining clock and routing dependence that can mimic a changing travel time. To derive a tidal or Einstein reading for OW-26/27, the open comparison is an independently ranged transverse separation or area on the same source intervention, with the relevant null or free-motion response and source normalization. The mounted chain has no such calibration. For the actual geometric ambiguity on these preparations, see the [prior area and volume comparison](../README.md). No change to the reference repair is required for these tests.

## Replay

The two bounded Level 202 openings (1501 and 1502) and their sixteen four-grant source placements are reconstructed with the registered original preparation. The acquisitions check the source prefixes against the [1501 archive](../../cut_variance/nested_sources/books-202-1501.json.gz) and [1502 archive](../../cut_variance/source_telemetry/held_work/source_amplitude/parity_report/recovery/held/books.json.gz). The experiments cover these bounded openings and mounted instruments. Whole-sphere or astronomical observations remain outside the tested domain.

From this directory, use the simulator's Python environment for the first two commands. The last three use the Python standard library and the repository's receipt readers.

```sh
python -IB acquire_beams.py
python -IB dual_beams.py
python3 -ISB read_beams.py
python3 -ISB read_clocks.py
python3 -ISB phase.py
```

The [first protocol](PLAN.md), [single-emitter books](books.json.gz), [joint books](dual-books.json.gz) and [full routing results](readings.json) are stored beside the code. Check the Lean file from the repository's Lean project with `lake env lean /absolute/path/to/Reciprocity.lean`.

# Which records can a change of offers reach?

**1 · 2a · 2b.** On the [ordinary L3-1663001 delivery](../clock_past/fresh/README.md),
allow either order and arbitrary finite values of both opening reports on **all
three seams of the source at every subsequent active write through the
deadline**. Hold the other fresh errors fixed by write, detector and physical
address. Respect the native no-tie and valid-read conditions. Even this
enlargement of the [six actual interventions](PLAN.md) cannot change the
target's local measurements or imported journal through the stated deadline
under the hand coupling below.

A and B denote 0 and 1279. The numbers are local active closes with
reference increment π/(6 log 3). A matched label identifies the same
repair round for comparisons without calibrating simultaneous proper times.

| After | Through | Appointment path | Gap at deadline | Certain vacancies | Certain doubles |
|---|---|---|---:|---:|---:|
| A6 | B15 | yes | 17 | 51 | 40 |
| A8 | B16 | yes | 18 | 51 | 40 |
| B109 | A119 | yes | 6 | 22 | 3 |
| B110 | A121 | yes | 15 | 23 | 11 |
| B15 | A25 | no | 6 | 30 | 10 |
| A101 | B110 | no | 14 | 23 | 12 |

Gap is the fewest home adjacencies from the target to any possibly
changed journal, including previous-version imports. It is positive
on every tested write. It gives no optical length or travel time.
The first four paths in the [clock argument](../clock_past/fresh/CLOCK.md)
therefore do not by themselves establish capacity for this signal.
The last two failures cannot make either comparison spacelike. The
result is conditional on the particular observed background draws,
not a prohibition for every history, preparation or decoder.

## Finite implication

1. Recover each permanent seam's winner from the two openings, even
   at equal splits. Away from the source the same error difference
   fixes the winner because the central field adds equally to both
   readings. A changed common term may still change the readings.
   The [priority](../../unison_shuttle/law.py) of a seam is fixed if both
   input loads are fixed and either the previous closing reading is fixed
   or the loads are equal. The ballot tie order stays fixed. Retain all
   local permutations preserving the relative order of those fixed seams.
   Global consistency can only remove permutations.
2. Bound the input load at every **named endpoint** of every contact by
   [0,2]. For a home with current load x, incoming peer load y and
   own winner bit b, the [new load](../../chime/sphere.py) is
   floor((x+y+b)/2), increasing weakly in every argument. In each
   retained order start with the previous close's interval, apply
   this formula at both extrema and save the pre-contact intervals.
   At a source seam allow b in [0,1] independently on both sides.
   Take the hull over local orders, matching incoming intervals at the
   reverse endpoint of the same physical seam. Repeat to stability.
   Every actual trajectory survives each iteration by induction along
   its own three contacts. The nested finite integer boxes terminate.
   A pair can change only if an input interval has width or a free winner
   acts on an odd total. Mark both ends, plus each home whose order
   could change. This covers appointments, words and read availability.
   A guaranteed vacancy and double keep the global consent flag at 3
   on every tested write.
3. Start with no changed field. The [mesh](../../unison_loom/connection.py)
   reads loops before its kick. Mark each ring touching a previously
   marked link, then every seam of those rings and every seam with a
   possible changed gain. Retain old marks. This covers closing
   readings, the next opening's common shift and the next priorities.
   It allows the ring force to act beyond a contact neighborhood.
4. For the [hand](../../unison_loom/law.py), seed changed pulses, marked
   links, changed local comparisons and previously marked hands.
   Close under all possible swaps, ignoring their order. These include
   measured words 12, 28, 52, 68 and all possibly changed pairs.
   A guaranteed unchanged read mask with a read resets the hand after
   observation. A [journal](../../unison/versions.py) combines local
   measurements with its own and three neighbors' **previous** prefixes.
   Advance that import once per write. No sign steers the next repair.

## What matching the noise means

The hand bound couples independent uniform draws by home and write.
It guarantees equality of conditional **distributions** outside support
given the non-hand inputs. The [actual simulator](../../unison_weave/law.py)
draws a vector over active homes. Changing the read mask can move
another home's index in that stream. This can change recorded signs
and hashes in a fixed-seed comparison even when the detector probabilities
are unchanged.

The full archive check compares both delivered copies in each of seven
settlements. Every observed change of appointment, word, trigger, opening,
closing or loop report lies within its corresponding bound. The B109
and B15 runs had respectively 78 and 157 changed signs outside the
addressed sign bound across all homes through their deadlines.
Every one had a different draw index. The other four had zero.
A25 in the B15 comparison reports minus in both runs. It uses different
draw indices. No inference of a transmitted hand signal follows.

As a control, dropping the measured winner at every even split leaves
the B15 to A25 exclusion undecided by this bound. Those winners matter
because altered contact inputs can turn an even split into an odd one.

## Replay

[Reader](support.py) · [Certificate](support.json) · [Checks](test_support.py)

The certificate packs the lower-address winner bits for 39 distinct
writes in permanent mesh order, most significant bit first, then base64.
Each history row gives write, gap, marked journal count, possible gain
change count, guaranteed vacancies and guaranteed doubles. The small
replay uses the [matched records](../clock_past/fresh/view/) and these
bits. Only the full deliveries independently check even-split bits.
From the repository root run

```sh
m=model.candidate_laws.unison_thread.signal_clock
python -m pytest -q model/candidate_laws/unison_thread/signal_clock/test_support.py
python -m "$m.support" ../runs/thread-clock-past-166 ../runs/thread-signal-clock-167 \
  | cmp - model/candidate_laws/unison_thread/signal_clock/support.json
```

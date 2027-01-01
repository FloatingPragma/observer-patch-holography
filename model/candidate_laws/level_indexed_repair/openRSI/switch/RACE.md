# Which earlier clock reading survives the change of launch?

**2a and 2b · Pair 21, bounded Level 202, seed 1477.**
Observer 52 receives from 33, answers 33 and reads **137** from
7 on credit 66. On the **next** receipt 52 reads **138 or 139**.
Its entire ordinary journal agrees across the three openings.
The distinction is already present in **7's issue of ticket 53
to 16** before the intervention. The local issue credit is exactly
the number 52 will read on 67. The ordinary receipt at 16 has
the same contact key in all three openings.

This concerns the [substitution][sub] after twenty pairs of the
[original experiment][pair]. Pay at 33 and release at 33 instead
of 7, then retain the reference from 20. The openings in archive
order are `3,3,0,0,0`, `4,0,1,0,1` and `4,1,1,0,0`. The first two
give 138, the third gives 139. This split is retrospective. The
first receipt of 18 stays through 9 with 139 in all three cases.
There is no evidence here that varying this earlier reading
changes that first arrival.

## Recovering every recorded report from the ordinary payments

Use the [forty archived releases][train] up to the cut.
Keep just the final **four releases** (both purchases in pairs 19
and 20). Continue with the ordinary payments on the tested arm.
Only the saved routes and the source's own credit at the cut
are needed. Each route follows the sole mobile unit, using
matched payments. The apparatus supplies the order between
cleared releases.

For a given registration, take the source credit at the cut and
subtract its receipts during the four earlier releases. Call the
result c. At the start of the suffix the source knows c. Each
unknown report elsewhere can range from zero to c. On receipt
the source advances its count. Every other receiver keeps the
larger report from itself and the sender. As soon as either has
news traced to the source within this suffix, that news is at
least c and dominates either possible initial value. Hence a
single exact value or an unknown flag suffices by induction.
The [replay](race.py) checks the resulting values against the
archived reports, including blanks and all returns.

| Recorded comparisons after the cut | Entries fixed from four | Still ambiguous from three |
|---|---:|---:|
| Original 18 continuations, both directions of 18/7, 18/33 and 16/7 | 276 | 6 |
| Six substituted launches, 7 read by 18 and by 52 | 54 | 2 |
| Six repeated original launches in the substitution check, same two readers | 51 | 0 |

The last line repeats the 18/7 comparison. The copies share
the ordinary payments. No single journal has all
these registrations. The first-pair controls in the upstream
reader have no such four-release history and are outside this claim.

Four is minimal among contiguous whole-release suffixes under
the stated unknown initial bounds. With just three, 33's first
report of 18 after payment at 52 remains undetermined in the six
original cases where that purchase occurs. So does 52's first
report of 7 in the two substitutions on the third opening.
Where no new source news reaches the reader, assigning initial
values zero everywhere else or c everywhere else gives different
reports on the same subsequent payments. Both choices satisfy
the bounds, with c positive here. This proves a limit on this
inference from a shortened history. It does not assert that
either assignment can replace the actual earlier preparation.

**The route that separates the clocks.** On the 33 substitution
above, the release begins

    33 → 52 → 33 → 16 → 33 → 54 → 33 → 52.

The first report at 52 is 137. At the turn through 16 the
carried maximum becomes 138 or 139. It passes unchanged through
54 to 52. Both are readings before 18 receives the first
payment of this release. The number agrees with the earlier
7-to-16 issue credit on all three histories. The changing
reading is calculated from the ordinary paths and checked on
the registered copy. Matching the two doors and the first
mark at 52 cannot fix the next mark there.

## How much extra information is needed without a launch label?

At 52's first receipt after the cut (credit 66) let I be one
if 33 paid and O be one if 52 immediately answered 33.
The [two-door result][blind] already separates the first
arrivals at 18 on the original panel. In the twelve original
blanks, the reference starts 20 → 9 → 18 → 35 → 52. The use of
52 in those cases is reconstruction after 18's receipt.

For all direct readings at 18 including the substitutions, ask
one additional question of **33's ordinary book**.

* For I = 1, just before the issue to 52, did 33 receive from
  16 or pay 54? The former identifies the continuation carrying
  7's new number. The latter identifies the replacement. This
  local distinction precedes 18's receipt on both paths.
* For I = 0, use 33's first operation after the cut. It is
  a payment to 54, a receipt from 16 or a receipt from 52.

This is a three-valued answer T, with no grant, run label or
release boundary in the reader. The direct column lists 7's
reports at 18 starting at credit 104. The via column gives 33's
reports to 18 where they were registered. Each row occurs on
all three openings. A dash denotes an unregistered comparison.

| I,O | T at 33 | Payers of 18 in order | Direct | Via 33 |
|---|---|---|---|---|
| 0,1 | pay 54 | 9,35,9,7 | 139,139,139,142 | 82,83,83,84 |
| 0,1 | from 16 | 9,35,9,7 | 139,140,140,141 | 82,84,84,84 |
| 0,1 | from 52 | 9 | 139 | 82 |
| 0,0 | from 52 | 9,35,9,7 | 139,139,139,142 | 82,83,83,85 |
| 1,1 | from 16 | 7,9,35,9 | 141,141,141,141 | 84,84,84,84 |
| 1,0 | from 16 | 9,35,7,9 | 140,140,141,141 | 84,84,85,85 |
| 1,1 | pay 54 | 9,35,9,7 | 139,139,139,142 | — |
| 1,0 | pay 54 | 9,35,9,7 | 139,139,139,142 | — |

The first three lines have identical **entire ordinary prefixes**
at 52 through the response on 66 and three distinct direct
sequences. A binary answer cannot recover them. No single
additional local clock reading at 52 is assumed.

**All directions.** Keeping T alone still misses a distinction
on the other copies. When 52 paid for the original preparation,
33's first report of 18 is 101 on the first two openings and 102
on the third. The complete ordinary journals of 16, 33 and 52
agree between openings for each fixed original setting. A
single earlier bit z resolves the remaining ambiguity. Set it
to zero if 9 heard from 18 at credit 75, one otherwise. On
these openings the earlier issue of 7's ticket 53 to 16 was at
138 + z. The two variable reports above are 101 + z and 138 + z.
Neither empirical relationship is assumed on other openings.

Even for the full recorded comparison, a **joint answer with
three possible values conditional on the doors** suffices.

* For 0,1 use T. For 0,0 use z.
* For 1,1 use zero for a receipt from 16 and 1 + z otherwise.
* For 1,0 use zero for a payment to 54 and 1 + z otherwise.

The replay checks equality of all recorded answer sequences
within every cell, treating the six repeated original launches
as controls. The lower bound above applies unchanged. This
compression can require two observers to compare their books.
It is a statement about shared information on these histories.
It supplies no new passive registration at 52 and does not
assume that 52 knows z at credit 66.

## What three matched returns cost a timing model

On the original active arms A (payment at 33) and B (payment at
52), use the [issue identifications][order]. Test a proposed
conversion with one fixed duration per directed
contact across all occurrences on both arms, at least f > 0. Each intermediate turn u → v → w
can have its own fixed nonnegative wait at v. Compare each issue
with the indicated return on the same observer. No sender wait
before the issue or receiver wait after the return is included.
The following three equalities of converted durations are test
hypotheses. Equal ordinary journals alone do not establish them.

| Matched interval | Flights A | Flights B | Wait forced by joint equality |
|---|---:|---:|---|
| 7 issues at 140, receives at 141 | 6 | 80 | 33 → 52 → 33 at least 74 f |
| 9 issues ticket 26 at 76, receives at 77 | 2 | 8 | 9 → 18 → 9 at least 6 f |
| 7 issues ticket 54 at 141, receives at 142 | 76 | 2 | 7 → 18 → 7 at least **80 f** |

In each comparison subtract equal directed flights and equal
turns as multisets. The shorter path has only the displayed
turn in surplus. For the last interval the longer path has 74
surplus flights **and** the preceding row's 9 → 18 → 9 wait.
Thus on B the turnaround at 18 after credit 106 alone costs at
least 80 f. With absolute mismatches bounded by e9 and e7 on
the last two equalities the bound is 80 f − e9 − e7. An
independent resolution of that turnaround below this threshold
would exclude this joint conversion. The first row is the
existing single-return test.

The simultaneous bounds are sharp for these equalities. Set
all flights to one and all waits to zero except the three
displayed waits at 74, 6 and 80 respectively. The matched
durations are 80, 8 and 82. The issue gap between 7's ticket 54
and 9's ticket 26 still changes. On A, 44 flights lead from
7's issue to 9's. On B, 36 lead from 9's to 7's. Hence the
signed gap moves by at least 80 f even without fixed turn
prices. This example attains that bound too.

The witness fits the three specified equalities. It does not
hold an earlier cross-observer issue gap fixed. No lower flight
scale f, optical distance, tidal acceleration or gravitational
strength has been calibrated here. These comparisons give an
explicit joint test for such a proposed calibration on the
same records. The release numbers are dependencies. Only
the named observers supply the clock readings.

Run `python3 -IBS race.py` with Python 3.10 or later.
[Original replay][read] and [substitution acquisition][acquire]
give the underlying receipts. No native simulation is required.

[pair]: ../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/race/README.md
[sub]: ../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/race/SUBSTITUTE.md
[train]: ../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/README.md
[blind]: ../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/race/blind.py
[read]: ../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/race/read.py
[acquire]: ../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/race/substitute.py
[order]: ../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/race/ORDER.md

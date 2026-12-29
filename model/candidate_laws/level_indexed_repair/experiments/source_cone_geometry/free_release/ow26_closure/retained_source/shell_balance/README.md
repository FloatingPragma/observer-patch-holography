# Exterior observers can locate three stores of work

Twenty-one observers outside a prepared Level 202 region can tell which of three interior sites held a unit of work. All eight possible arrangements gave distinct readings. The unknown source sends them no report of its holdings. They count ordinary payments into and out of the region on their own books. The three units together replace 1,533 keV of work on the previously anchored standard. [Independent weighing of the same paid preparation](../README.md)

## Weigh it from the outside

Start with donor 2 and its three vacant neighbours. Let 2 pay all three, or directly fill any subset on matched copies. Complete a quiet environment with one reserve per other home out to five contacts. The filling makes no payment. The surrounding apparatus, three candidate positions, repeatable source copies and grant schedule are supplied. All probes then use unrestricted ordinary settlement.

In the outer experiment, each of the 21 homes at depth six receives one new grant in turn. Repeat this sweep. A working observer outside each cut records which neighbouring homes inside it paid or received. The signed reading is payments **into** the cut minus payments **out**. The five cuts have 6, 12, 15, 21 and 27 crossing contacts.

| Initially occupied sites | Net inward after two sweeps | After three sweeps | On sweep four alone |
|---:|---:|---:|---:|
| 0 | 0 | 3 | 0 |
| 1, any location | 0 | 2 | 0 |
| 2, any locations | 0 | 1 | 0 |
| 3, by either preparation | 0 | 0 | 0 |

Every cut gives the same table. The amount in the unknown source is the blank's reading minus the unknown reading once the blank has filled. The exterior observers can certify this condition: their net three inward payments account for all three original vacancies. There is no funding or loss inside, and no initially occupied home can lose its last unit. For the same initial doors and common funding, the finite monotonicity result ensures that every home filled in the blank is also filled in a more heavily loaded arm. This removes the need to inspect a hidden specimen at the end. Separate local challenges verify the conclusion. With a three-grant pulse at the centre the first net *outward* reading instead equals the original count, followed by three outward on every arm. [Finite proof and scope](Balance.lean) · [Registered total-work test](PLAN.md)

Conservation fixes a crossing density per enrolled contact. For three deposits its contrast per contact is 3/6 at the first cut and 3/27 at the fifth. Contact depth and counted doors have yet to be calibrated as proper radius and area; the subsequent zero-contrast sweep is directly observable. These measurements establish a weighable source and its response to the probe. To infer its gravity still requires a source-to-stress implication and a held clock, light or freely released probe reading.

## Locate it without opening the specimen

Call the candidate homes A, B and C in physical name order: 7, 25 and the home ending 788037. An attempted shortcut failed. For each of 21 exterior callers, we followed the first fully funded flight that encountered the source. Nine flights visited B and C, and twelve visited all three. None visited just one. [First profile test](PROFILE_PLAN.md)

On matched copies of the **blank**, neighbouring observers then measured which of 319 homes could pay and which three doors each home used in succession. From these paid calibrations, the cyclic repair rule predicts the exterior records for each hypothetical source. The forecast chose an exterior caller and 23 releases. Its net counts resolve seven classes. To distinguish A+B from A+C, a second forecast used a different caller and the gross number of inward crossings on its eighteenth release. Both forecasts were frozen before their corresponding new detector runs. [Choice of callers](ADDRESS_PLAN.md) · [Second comparison](CROSSING_PLAN.md) · [Frozen numbers](FORECAST.md)

| Original source | Net inward counts after 9, 12, 18 and 23 releases of first caller | Second caller, inward crossings on release 18 |
|---|---|---:|
| Empty | 1, 2, 2, 3 | 3 |
| A | 1, 2, 2, 2 | 3 |
| B | 1, 1, 1, 2 | 3 |
| C | 1, 1, 2, 2 | 3 |
| A+B | 1, 1, 1, 1 | **3** |
| A+C | 1, 1, 1, 1 | **5** |
| B+C | 0, 0, 1, 1 | 3 |
| A+B+C | 0, 0, 0, 0 | 5 |

For each prefix, a separate run finishes with 17 marked exterior senders paying the 21 readers. Each reader closes its own count on its first marked receipt. These marks cross none of the measured cut edges. Comparing two such closed runs isolates pulse 18 without synchronising the readers or knowing a time between pulses. Ordinary clearance between grants and the final marking are parts of the apparatus. The paid triple and the directly filled triple agree on both callers. Both padded Level 202 collars give the same records and the evaluated profiles lose no work to a collector. The decoder uses only the exterior notebooks of the unknown and the prior calibration. This is a measurement of a repeated finite preparation on a specified menu of sites.

## Does the directional reading superpose like a weak force?

The eighteenth probe of the second caller gives three inward payments for the blank, A alone and C alone, and five for A+C. B changes none of these four readings. This gives a mixed difference of **two payments**. Any detector whose output is a fixed offset plus independent contributions from A and C gives a mixed difference of zero; its maximum error on those four readings must therefore be at least half a payment. Three of the readings alone would have predicted three on A+C.

This comparison ties the optical response to the independently weighed source and identifies a joint routing effect on the same preparation. A proposed direct, linearly calibrated measurement of a weak-field acceleration component would have to pass superposition in its linear regime. A thresholded detector, an acceleration magnitude, or a field-dependent trajectory can itself respond nonlinearly. The observed crossing count therefore needs its own transfer to calibrated acceleration or bending before it can test the gravitational field equations.

## Can we weigh each deposit by its pull?

An exterior observer sent a grant through all three source sites and received both B's and C's marks on its next receipt. [One measured interval bounds three local clock intervals and two distances](CLOCK_RANGE.md). This return occurred after the probes filled the source vacancies.

The same exterior meters identify A alone, A+B and A+C. A [three-preparation comparison](SOURCE_SWAP.md) shows how a local observer could use two calibrated ranges to weigh B relative to C by their effects on a released probe. A second observer at a different measured angle supplies a test of the inverse-square law. Both observers can keep their own clock units.

## Replay

The [late-grant experiment](residual/README.md) locates the extra unit at every measured cut of the echo. A [source that sends its own report](wake/reporter/prepaid/README.md) preserves the original work contrast through a separate exterior probe. The [report-route controls](wake/reporter/echo/README.md) distinguish the source location from the origin of that probe's response.

Run `python3 -ISB read.py` here for the independent ticket checks, measured blank calibration, forecasts and decoding. Native replays use NumPy, a C compiler and the reference-law dependencies. Run `python3 -IB acquire.py`, `python3 -IB profile.py`, `python3 -IB address.py forecast`, `python3 -IB address.py observe`, `python3 -IB crossing.py forecast`, `python3 -IB crossing.py observe` and `python3 -IB sealed.py`. For the finite balance and monotonicity implications run `lake env lean /path/to/Balance.lean` in the RER Lean project.

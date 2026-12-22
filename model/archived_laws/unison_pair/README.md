# Can another home weigh the packet?

**In the Unison Pair material channel, home 319 can distinguish
three rest readings from delivered clocks and mirror counts alone.**
They are 4, 8 and 12 in beam units. A detector at a different
home then counts what the packet releases. The comparison works
on the selected guide. A faster signal present at the same homes
changes the inferred interval. The final law remains open.

The memory runs separately on [Spindle](../unison_spindle/README.md)
and [Loom](../unison_loom/README.md). These are new experiments on
the same L2 booking 6093. Only the original repairs, appointments
and field evolution come from the parent laws. The material,
its clocks, guide and counters are additional rules. Neither
parent acquired a new weight measurement.

[Local rule and first failure](PERIOD.md) · [Link](guide.py) ·
[Clock transfer](clocks.py) · [Weighing](weigh.py) · [Replay](#replay)

## 1 · Substrate

Each list of two kinds of marks supplies an ordered comparison
of each entry with every entry. Matching entries give one
directional unit each. Opposite entries turn a carried watch.
The [period identity](PERIOD.md) gives, for identical lists,
\[
 E^2=P^2+C^2.
\]
Here \(E\) counts matched entries, \(P\) their signed excess
and \(C\) the opposite entries. They are counts for this rule.
A free pulse has just one direction. A packet at rest has the
same number of marks on both sides. A join uses actual incoming
units and emits the redundant block. All individual labels
survive. A pure pulse at the mirror exchanges its units with
the packet's surplus. The other bank counts these units.

### Why change the link?

The first implementation makes an advance and a tick together
on some contacts. That violates a necessary clock bound between
those contacts. No ordering fixes all of them. The changed link
requires \(h\) advances to reach its next home. The moving
register retains all intervening clock operations. Its time
and place can be compared at the homes. No intermediate position
on the link is reported.

Take \(P>0\) in the direction of motion. At the \(j\)-th service
the even order has made \(\lfloor jP/E\rfloor\) advances and
\(\lfloor jC/E\rfloor\) clock operations. Thus the first landing
requires \(d=\lceil hE/P\rceil\) services and gives
\(t=\lfloor dC/E\rfloor\) clock operations. Both desired slopes
are exact at **every** landing if and only if
\[
 P\mid hE,\qquad P\mid hC .
\]
Necessity follows at the first landing. For sufficiency apply
the same formulas to each multiple of \(h\) and subtract.
The least \(h\) is \(P/\gcd(P,E,C)\). The two preparations
in the first experiment require multiples of 3 and 15.
**We chose 15 using this calculation.** It is a property of the
instrument and the two tested orders of motion. There is no
fixed finite choice for all list sizes. A single list \((a,1)\)
has \(P=a^2-1\) and the gcd divides 2.

## 2a · Observer measurements and effective quantum fields

### The readings used for the forecast

The [reader](weigh.py) receives the two reference pulse
comparisons, the start mark, the first landing and the amount
returned by the opposite mirror. Further reference pulses test
the calibration. All preparation words, beam settings, remaining
arrivals, refunds and final counters are withheld from the estimate.
The mirror measurement can occur later than a withheld record.
The test is a prediction across instruments on a completed delivery.

Measure the stationary and moving intervals \(d,t\) for one link,
the one-way reference delay \(l\) and the mirror count \(p\).
On this link the contact test requires \(d^2=t^2+l^2\).
A homogeneous preparation with both slopes exact then gives
\[
 m=p\,t/l,\qquad e=p\,d/l .
\]
The estimate uses no initial number of lists. It predicts the
two counters after reflection to be \((e-p)/2,(e+p)/2\).
The absorbed and refunded counts must be
\(f=(p+e-m)/2,\ b=(p-e+m)/2\). Independently of the clock
inputs the two work readings must give \(m=2fb/(f-b)\)
for \(f>b>0\), by substituting \(p=f+b,e=m+f-b\) into the
period identity. The observations use separate counters. The
identity and the forecast depend on the same candidate rule.

| Mirror | Stationary | Moving | Rest reading | Absorbed | Refunded | Final counters |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 3 | 25 | 20 | 4 | 2 | 1 | 1 and 4 |
| 15 | 17 | 8 | 8 | 12 | 3 | 1 and 16 |
| 9 | 25 | 20 | 12 | 6 | 3 | 3 and 12 |

These are integer counts without sampling error for a given
release and apparatus. There is no error estimate for extrapolation
to other repairs. The first and last rows have identical clocks.
Neither time nor speed alone weighs the packet.

### What varied without giving the scale the answer?

Launch a beam of twelve units at each of the first twenty local
openings at each end of a two-link route. Use separate equipment
for each launch. In the preparation chamber each contact with
equal outgoing loads contributes two balanced lists. Each list
has one entry of each sign. Unabsorbed units stay in the chamber.
This preparation rule sets the possible readings. No force from
the original electric field holds the packet together.

Initially the chamber used the three contacts at pump arrival.
All forty shots gave one reading. No substitution by a different
mirror count was possible. After inspecting the early contacts
at 0 we changed the chamber to store its own preparation from
the local opening until arrival. The pump and chamber have
matched arming numbers by construction. The new route starts
at 208, takes its least numbered neighbour then the least
numbered onward neighbour. The estimator is unchanged. This
tests a second region of the same history.

| Route and capture | Reading 4 | Reading 8 | Reading 12 | No crossing |
| --- | ---: | ---: | ---: | ---: |
| 0, 3, 1 at arrival | 0 | 0 | 40 | 0 |
| 0, 3, 1 at opening | 2 | 8 | 26 | 4 |
| 208, 192, 176 at opening | 3 | 7 | 26 | 4 |

The table holds separately for each parent. On each early
route all 36 forecasts agree with the work and release counters
and the three later crossings. Substituting a different measured
mirror count for each detected packet fails in all 36 trials
on each route. For four absent signals the chamber keeps the
entire beam. The reader assigns no mass. The independent
preparation check finds no eligible contact in those cases.
Overlapping preparations and the matched parent laws give no
independent frequency estimate.

## 2b · Emergent consensus universe

### How the three displays are compared

Each home has a quiet packet and its own display offset and
gain from local opening words. The first home's gain fixes
the unit. The [clock reader](clocks.py) discards shared row
positions and receives local display marks only at events.
The quiet operations still use one admission per turn.

Call the three homes A, B and C in traversal order. Use two
challenges from A to C. Each passes B twice. The interval
between departures divided by the interval between outward
receipts at B converts B's display increments to A units.
Apply the same procedure at C. From the first round trip
subtract the converted time between the two marks at B and
halve the result. This gives the A to B delay under reciprocal
transit. At C subtract the reply wait instead. This gives the
A to C delay. Place each first outward receipt at A's departure
plus the corresponding delay to fix the two offsets.

A third challenge and all three reverse probes test those
maps, with waits of zero, two and one. They predict the
individual crossings and replies. The omitted challenge
returns nothing. A further affine relabelling of both
receiving displays preserves the comparison. A late one-mark
change at the middle tap fails. The calibration assumes
constant reciprocal passage and known local reply handling.
An asymmetric delay can trade against an offset.

### Which signal gives the distance?

On 0, 3, 1 the two fixed impulses use five different channels
in both directions. Each entry gives the first two consecutive
pairs of stationary and carried counts. They repeat after reflection.

| Pulse delay per link | Four incoming | Twelve incoming |
| ---: | --- | --- |
| 1 | (2,1) (2,2) | (2,0) (1,1) |
| 3 | (5,4) (5,4) | (4,1) (3,2) |
| 14 | (24,19) (23,18) | (16,7) (16,8) |
| 15 | (25,20) (25,20) | (17,8) (17,8) |
| 16 | (27,21) (27,22) | (19,8) (18,9) |

Only the chosen 15 gives both slopes on both impulses. With
that calibration the invariant interval holds at every landing,
including the intermediate home. With the faster pulse at the
same homes \(d^2-t^2-l^2=224\) on each of these crossings.
So an observed pulse delay need not be a universal light time.
Waiting in the instrument remains a rival to motion through a
spatial interval. The apparatus does not establish physical
proper time, a three-dimensional geometry or gravity. The
packet is neutral and designed. No charge, spin, exchange,
species identification or electron mass follows.

## Replay

Use Python 3.13, NumPy 2.3.5 and one BLAS thread. Check out
Collider commit 5e1371f8276a9b01989c3dbc855c178da660f31d.
The forward contact service runs there. Python runs the rest
of the parent law and the added apparatus. An independent
reverse service reproduces each whole release. Homes on the
path and 319 check the delivery. Home 319 reads the counters.
The other parent gives the same apparatus readings. Its signs
and commitments have their own provenance.

~~~sh
python -m model.candidate_laws.unison_pair.release pair-run --collider "$LDC"
python -m model.candidate_laws.unison_pair.release pair-run
python -m pytest -q model/candidate_laws/unison_pair
~~~

Use a new folder for generation. The second command reopens
that folder. Compare the readings on another build. The local
manifest SHA-256 values identify specific releases. The first
experiment has [separate manifests](PERIOD.md#provenance).

| Panel | Parent | Manifest SHA-256 |
| --- | --- | --- |
| Offset displays | Spindle | 12fd8adb833fc29afaf4dfc4d4401fd63acecced537d9c84a4a2b6ed9e699cf2 |
| Offset displays | Loom | 4edbef861f58d2e47110ba87538606307497e58a47bcc1ad911842e28e425a19 |
| Capture at arrival | Spindle | f7fb93206c4a9ea2a5f19e55f37dfa89577843944a7896f70c0ba06f85cdc231 |
| Capture at arrival | Loom | fe1134e79230342aa487a72c9a7ee10a68ac5da1017a6bac4da3d0a0b33ab240 |
| Capture at opening | Spindle | 4b3a4017375b552acad8b739352c49f50433a2670a0c0b2dd2f2d26f7cd5dfce |
| Capture at opening | Loom | 7496a8f23620fa118a060cd6cbd50522156bf770b574421381b6081d9ef66930 |
| Route from 208 | Spindle | 49951614ad03ecc395eda60dfab65dc389130cdd1a12ac986a3938a77e94a0dd |
| Route from 208 | Loom | e0f7d0fce54ef7478bf03f2558e32330c24a99c0ce0e1b7793048f964542c906 |

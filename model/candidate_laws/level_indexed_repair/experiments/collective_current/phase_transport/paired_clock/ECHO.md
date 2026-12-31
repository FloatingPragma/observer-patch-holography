# Which branch changed the return?

**Level-Indexed Repair v0.1 · 2a and 2b.** A reporter can detect
a single travelling branch from the delay of a returned credit.
The delay disappears when both branches arrive. The same timing
comparison across two gates can stay fixed even when no pair
travels. The final law remains open.

## 2a · A reading three credits late

Use the [eight-stripe openings](README.md) on the bounded
Level 202 patch. For each of the gates M and N place each
of these reporters separately on the same opening.

| Reporter | Chart site | Register at rotation zero |
| --- | --- | ---: |
| H | (−1,−2) | 64140 |
| K | (0,−3) | 64158 |
| J | (1,−1) | 64130 |

The two standard monitor slots record the greatest credit
of the other observer learned through payments. Changing
placement preserves the working books in the prepared region.
These are matched placements. A single reporter receives
one gate's marks in a run.

For a gate credit c record three readings.

* F is the latest reporter credit known at the gate on c.
* A is the first reporter credit that has learned at least c.
* R is the last credit in that intake, confirmed by a debit.

Calibrate with both stationary branches present and no flight
(q=3). At the reporter's calibrated R for c=9 or 15, read the
gate mark in the new run. On H looking at M for c=9, this
means reading the mark at H's credit 14.

| Branches at M | Payers starting at M credit 7 | Mark on H credit 14 | R |
| --- | ---: | ---: | ---: |
| None | 1 | 9 | 14 |
| Either one | 2 | 8 | 17 |
| Both | 3 | 9 | 14 |

On all three reporters, with one branch the mark at the
calibrated R is c−1, and both A and R advance **three credits
later** than in the calibration. With none or both the mark
is c and A and R keep their calibrated values. F stays at
its calibrated value in all cases. Thus the delay reads
the parity of the number of branches. It does not give a
signed charge or the number of particles.

There is a local reason to check parity. On the first visit
in the slot, the gate sends one payment plus the number
of branches, starting on side 0. Next it pays the remaining
doors through side 2. In particular **side 1 carries credit c
with zero or two branches, c−1 with one**. The [reader](radar.py) checks this door directly on all
5,088 comparisons. The report at a distant site also depends
on the later merging of messages.
Equality to the side-1 reading on this panel does not prove a
unique route.

## 2b · Timing a single moving pair

For a reproducible time convention use (F+R)/2 on each
reporter's credit scale. This is a radar date assigned at
the reporter. It requires no synchronized clock at the gate.
For q=255 the measured pairs (F,R) are

| Reporter | M at 9 | N at 9 | M at 15 | N at 15 |
| --- | --- | --- | --- | --- |
| H | (3,14) | (2,14) | (9,20) | (8,20) |
| K | (3,12) | (0,15) | (9,18) | (6,21) |
| J | (5,11) | (2,14) | (11,17) | (8,20) |

Each fixed gate gives a six-credit interval, two repeats
of the three-credit pattern. From M at 9 to N at 15 the
outgoing marks advance by 5, 3 and 3. The returns advance
by 6, 9 and 9. The three radar intervals are **5½, 6 and 6**.
These are also the readings on q=51 with the middle moving
pair alone and q=3 with no moving pair. The two gate events
are selected by the local credit numbers. Only q=51 and
q=255 have the corresponding travelling meetings.

The cross-gate difference survives a single branch because
the same three-credit delay occurs at both ends. With the
stationary preparation switched off, all three radar
intervals become six. This is a change of apparatus on
a matched moving launch. Counting the first acknowledgement
A instead of closing its intake can also change the result.
For H on the original 89 settings, 74 give six and 15 give
5½ with A. All 89 give 5½ with R.

### What can be calibrated?

For reporter X write the radar readings as D at M and N.
Use the no-flight offset D(N,9)−D(M,9). With the resting
pair it is −½ for H and zero for K and J. Subtracting these
offsets from the cross-gate readings gives six in every
case. That comparison predicts the observed difference
relative to the blank. Interpreting it as a physical flight
duration requires the two credit-9 events in the blank to
date the same phase. The books do not establish that.

Indeed if the date at a gate is a proposed event time plus
an unknown constant bias for that gate, adding a constant
to all N event times and subtracting it from every N bias
preserves the dates and changes the flight duration. The
calibration fixes this freedom by convention. A round trip
of the same excitation to one reader or an independently
verified synchronization could test it. The [first-route
constraint](PROOF.md) also leaves open how to compare the
same clock at rest and in flight.

## Checks and failures

The [reader](radar.py) checks both window sizes against the
[monitor books](radar_run.py). Each row counts settings once.
Every placement contributes both gate credits and both windows.
The two windows agree on the reported comparisons.

| Settings | Number | All fixed-site F and R changes equal six | Parity comparisons correct |
| --- | ---: | ---: | ---: |
| Original, S on | 89 | 41 | 2,136/2,136 |
| Additional rotation 1, descending priority | 59 | 11 | 1,416/1,416 |
| S off, rotation 0, ascending priority | 64 | 0 | 1,536/1,536 |

The parity rule was found after reading the original settings.
The next 59 use previously untested launches on that orientation
and priority. The final 64 add monitor placements to previously
tested openings with neither stationary branch. Use q=0 as
their calibration. The counts include the calibration itself
where applicable. These are related comparisons without a
statistical independence assumption. Echoes can extend beyond
the regular chart. Agreement on two bounded windows establishes
no result on the unobserved part of the complete sphere.

The simple six-credit forecast for both fixed gates fails
when successive launches have different parity. Without S,
even the blank at K looking at N advances from F=0 to 5.
Keep those failures separate from the successful prediction
of the cross-gate difference. None of these comparisons
isolates the proper duration of a material clock.

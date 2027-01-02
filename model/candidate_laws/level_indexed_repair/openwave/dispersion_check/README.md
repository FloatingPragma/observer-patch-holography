# Three receivers time the positive lobe

**2a and 2b · OW-29 · Retrospective.** On the [free pulse](../../experiments/collective_current/phase_transport/radiated_phase/README.md),
waiting one source mark postpones the positive lobe by exactly one common
receiver period at each receiver, under the delay hypothesis below.
The same comparison leaves each negative lobe free to move.

Run `python3 -IBS read.py` here. Use the [460 signed books](../../experiments/collective_current/phase_transport/radiated_phase/chronology/README.md)
per bounded Level 202 run. Count completed intakes containing the named
clock payer. These marks occupy intake numbers 1, 3, …, 17. All nine
read zero on both blanks. A crest takes all three payers and a trough
only the clock payer.

| Receiver | Payer | Immediate crest, trough | Delayed crest, trough |
|---|---|---|---|
| 64157 | 64132 | 2, 3 | 3, 4 |
| 62751 | 62748 | 4, 5 | 5, 6 |
| 62737 | 63112 | 6, 7 | 7, 8 |

## Which intervals agree?

Date a completed intake, keeping these dates strictly ordered at each
station. For an issue in the next outgoing group take the positive
delay from the sender's intake to the receiving intake. Assume it
repeats on the same directed contact for the same complete sender
intake and outgoing words, across runs too. This lets stations differ
and ignores older history. Pair payments by endpoints, ordinal and
payload. Use only the first 17 intakes per book, omit issues without a
prior intake and those from the five launch sites, and retain the
undirected component of 62751's first intake.

For two matching passages, subtract their delay equations. The difference
of sender dates equals the difference of receiver dates. Chain these
equalities in either direction, allowing different intermediate ordinals.

1. On the blank start with the interval from mark one to two at 62751.
   The chain reaches **all 24 consecutive intervals**, giving each the same
   period $T$.
2. Compare the blank with each release, aligning the first intake of 62751.
   The chain reaches **48 of 54** marks at the same date as on the blank.
   Each first mark and each crest transfers. Measured from its own first
   mark each station therefore records a crest at $T,3T,5T$ respectively,
   then at $2T,4T,6T$ on the delayed launch.

## A control for the six exceptions

One permitted fit sets each retained passage to 8 arbitrary units,
giving $T=32$. A second shifts only the three trough dates by 1, 2 and
3 units respectively on both releases. The checker verifies positive
delays, every required equality and local order in both fits. The
crest-to-trough times can therefore differ between receivers even with
one common calibration of the crests.

These are intake dates on the retained comparisons. Changing station
offsets slightly while adjusting directed delays preserves the test.
The result supplies neither one-way travel time nor distance. A Maxwell
claim still needs transverse electric and magnetic responses on this pulse
and an independently calibrated limiting speed.

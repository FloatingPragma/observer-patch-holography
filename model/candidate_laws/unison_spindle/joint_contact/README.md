# Can receivers rule out missed turns?

**Yes for a shared angle on the joint instrument at
Level 2.** Receivers 0 and 319 restrict the triplet
turn to **[0.421875, 0.671875] radians**. The test
allows arbitrarily many missed turns of either sign.
It also rejects doing the turn before the first pulse
or after it, each with a free pair of common angles.
The moving sample gives the same decisions. The
Level 1 interval includes zero.

The bound depends on applying the two operations
together. A finer alternating sequence can hide many
extra turns even at the prescribed frequency ratio.
Unison Spindle remains the reference law and Loom
the control. The final law has not been found.

## 1 · What changed in the repair?

In Unison Spindle, each home turns its hand and then
compares with its first neighbour. Let those operations
act together in a [single exponential](METHOD.md).
The first pulse can then change how much the sign depends
on the speed of the turn, even if the free hand would
return to its starting direction. Keep the port settings,
later appointments, hand transfers and binary reader.
This is a **separate instrument**. It makes no change to
the reference law in the simulator.

The [bookings](panel.py) use 48 Level 1 settlements with
receivers 0 and 79 and 96 Level 2 settlements with receivers
0 and 319. Each runs the joint instrument, ordinary Spindle
and ordinary Loom to consent. Across the 432 executions and
their byte replays, the two copies of each active history
agree. All three arms have identical transaction and field
files at each booking. The sign outcomes are separate.
The active histories span 3 to 119 reports at Level 1 and
13 to 687 at Level 2. Keep the shorter histories in full.

| Panel | SHA-256 of ordered manifest digests |
| --- | --- |
| Level 1 | `729b8d9c0030af8ae45247af7331d213e78a0b1af6ca8c736d2cab7de72e4cbd` |
| Level 2 | `389b1662190d7c01f6c376454867fffaa640f4b299f43cf79a27330261d97cd2` |

## 2a · What the signs distinguish

Keep a sign when the hand starts from preparation or
a reset at the opening of the report in which it fires.
Count a shared sign once.
Use the first 48 active reports or stop at settlement.
The moving sample restricts Level 2 to different start
and end homes with the same vacancy or double. Another
indistinguishable load could have taken part.

Use the [learned angles](../registration/BLIND.md)
on ordinary Spindle as the joint forecast. Keep each
control's own calibration for its forecast. Follow the
[common clock plan](PLAN.md) over the whole real axis.
The triplet has one angle $x$ and the doublet has its own
free phase. In each competing order let both vary freely
but keep the same pair across the sample. The signs test
a specified response with calibrated port action, carries,
resets and analyser and conditionally independent draws.
They do not require the simulator seed.

### One common pair of angles

Of 13,440 signs per arm at Level 1 and 174,702 at
Level 2, the counts below have exactly one opening.
The two probability calculations at the executed
angles agree within $4.65\times10^{-10}$. The
[direct check](audit.py) reproduces all signs through
the window from the separate draws, including the
longer hands excluded from the angle measurement.

| Joint instrument | Signs | Positive | Forecast total | Outer interval for $x$, radians |
| --- | ---: | ---: | ---: | --- |
| Level 1 | 7,454 | 2,051 | 2,048.86 | [−0.0625, 0.828125] |
| Level 2 | 90,501 | 23,883 | 23,650.45 | [0.421875, 0.671875] |
| Level 2 moving | 54,957 | 14,075 | 13,962.63 | [0.375, 0.6875] |

The learned triplet angle of about 0.52229 radians lies
in each interval. The joint generator can mix the axes
at two of the three ports. At the remaining port the
operations commute. The test keeps all 29,699 such
Level 2 signs. A commuting sign alone has exactly the
same forecast after a full extra triplet turn.

Each entry below is a signed excess over a competing
family's upper bound. Values above 2.39927 reject the
family, with the cutoff rounded up. The far column
covers $|x|\ge64$ under the joint generator. The
[full calculation](METHOD.md) also tests the entire
intervening range without assuming a frequency ratio.

| Delivered signs | Turn first | Pulse first | Far |
| --- | ---: | ---: | ---: |
| Joint, Level 1 | 1.36 | 0.84 | 3.15 |
| Joint, Level 2 | 4.51 | 4.54 | 10.62 |
| Joint, Level 2 moving | 3.84 | 2.80 | 8.43 |
| Spindle, Level 2 | −0.87 | 8.11 | 9.44 |
| Loom, Level 2 | 0.14 | −0.32 | 9.58 |

Every arm passes its three forecast checks on every
selection. Both controls keep their own turn-first
order, also on the moving and Level 1 selections.
Applying the joint model to either control constrains
that proposed explanation of the signs. It places
no bound on the missed turns of the actual control,
whose separate operations retain the [earlier
ambiguity](../contact_phase/METHOD.md#which-fast-clocks-remain-possible).
The common-angle comparisons together have risk at
most 0.00108 under the stated assumptions.

### Can different hands hide different turns?

Allow both angles to vary for every sign. On the joint
instrument the hypothesis that **every** $|x|$ reaches
$2\pi$ fails at Level 2. The [ordered tests](LOCAL_PLAN.md)
reach log evidence 12.568 on the full sample and 7.688 on
moving signs at this threshold. Both pass the preceding
thresholds and both stop at $\pi$. The cutoff is
$\log(1000)$, about 6.908. Level 1 just clears it
at 64 radians with 6.927 and stops at $8\pi$.
The same joint explanation fails at $2\pi$ on the
Level 2 Spindle signs. Loom gives no exclusion.
The nine sequences together use risk 0.009.

Could some hands make full turns while **all the others**
are almost stopped? The [second test](WINDOW_PLAN.md)
allows that choice at each reading. Keep the Spindle
frequency ratio for slow hands, and leave the fast
doublet free. At Level 2 at least **eight readings**
need $1/16<|x|<2\pi$. They involve at least five
starting address labels and two settlements.
These are simultaneous lower bounds. They do not say
which hands moved that far.

Both controls fall below the cutoff.
Log evidence is 10.232 for the joint instrument, 7.080
for Spindle and −8.616 for Loom against a cutoff of
7.601 rounded up. On moving signs alone the joint
reading gives 7.473, below the cutoff. With a free
doublet even on slow signs, no sample gives a positive
count. The twelve tests together use risk 0.006.
The [recorded scores](results.json) keep every failure.

### An independent field reading

A [second instrument](FIELD.md) reads the electrical
opening mean, closing and loop reports at the same
contacts. It uses no hand sign values. Count each
contact once per report. Divide the learned Spindle
angles by the gain of 1.02504 measured on 87,841
contacts in the [earlier Spindle panel](../contact_phase/README.md#replay).
Multiply by the gain estimated on each joint sample.

| Joint sample | Contacts | Field gain interval | Predicted triplet angle | Largest deviation |
| --- | ---: | --- | ---: | ---: |
| Level 1 | 7,007 | [0.5610, 1.5129] | 0.51888 | 0.4981 |
| Level 2 | 85,342 | [0.8506, 1.1314] | 0.50423 | 1.7175 |
| Level 2 moving | 54,685 | [0.8320, 1.1964] | 0.51571 | 0.3541 |

All three directions pass the 2.03643 cutoff rounded
up. The [plan](FIELD_PLAN.md) treats Level 1 as
retrospective. On Level 2 the interval for the common
triplet angle per unit of field gain is [0.3728, 0.7899]
radians, rounded out. On moving signs it is
[0.3134, 0.8263]. These quotient bounds combine the
common-angle and field intervals. The field checks
and predictions have their own total risk of 0.0065.

The observed gains also fit one throughout. A constant
turn survives the same comparison. The field reader
integrates a whole report while the hand turns at
its opening. Agreement leaves their physical durations
undetermined.

## 2b · Can another clock imitate the complete record?

**Yes, to arbitrary accuracy in the ideal probabilities
if finer steps are allowed.** In the [full
construction](METHOD.md#through-the-last-private-read)
a slow turn split into $N$ equal steps converges to the
joint operation. Adding a full triplet revolution in each
step leaves that part unchanged. Fibonacci values of $N$
make the total doublet change approach a whole number of
turns too, even keeping the ratio $(3+\sqrt5)/2$.

The [complete count](seals.json) over both levels gives
3,026,480 active turns and 739,200 delivery turns in the
joint runs. Include every sign through the last private
seal. At $N=32{,}951{,}280{,}099$, even a test with all
these records changes its acceptance probability by
less than 0.000809 between the two descriptions. This
is a bound for an alternative apparatus conditional on
these settings. The large split is a mathematical
construction. The Collider runs use the joint operation
and the two ordinary controls.

An absolute upper bound on the turn therefore needs a
restriction on the instrument or another measurement
sensitive to what happens during the opening. The
calibrated single exponential gives a finite bound here.
A physical clock must also predict the intervals between
independently identified returns. These data establish
no such ranging relation, proper time or particle mass.

**Can the same home supply repeated readings?**
A [limit on stationary hands](STATION.md) follows from
the transfer rule on all three arms. A home can record
at most one active sign between exchanges. On 424
enabled relay candidates the two stations never both
have a fresh single-opening reading that stays at home
and uses a mixing port inside the respective intervals.

## Replay

Use Python with the model requirements, Node and a clean
[Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
at the revision in [the results](results.json) as `$LDC`.
Use fresh output directories. The [driver](run.mjs) settles
every arm and checks every output file against a second
execution. The [study](study.py) checks file hashes and
both deliveries, reconstructs the forecasts independently
and checks the recorded draws last. The level digest takes
the SHA-256 of the concatenated raw SHA-256 digests of
each booking's manifest in [booking order](panel.py).
It binds all three arms. Use [the calibration
panel](../contact_phase/README.md#replay) as `temp/meetings`
or generate just that panel with the first Python command.

~~~sh
p=model.candidate_laws.unison_spindle
python -B -c "from $p.contact_phase.shared import fresh, KEYS; from pathlib import Path; import sys; fresh.generate(Path('temp/meetings'), Path(sys.argv[1]), KEYS)" "$LDC"
python -B -m "$p.joint_contact.panel" temp/joint "$LDC" --workers 4
python -B -m "$p.joint_contact.study" temp/joint --workers 3 --out temp/clock.json
python -B -m "$p.joint_contact.field" temp/meetings temp/joint --study temp/clock.json --workers 3 --out temp/field.json
python -B -m "$p.joint_contact.seals" temp/joint --study temp/clock.json --out temp/seals.json
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/unison_spindle/joint_contact
lean model/candidate_laws/unison_spindle/joint_contact/Contact.lean
~~~

Compare the files with [clock readings](results.json),
[field readings](field.json) and [seal counts](seals.json).
Allow rounding differences in scores and verify counts,
manifests and decisions exactly.
The short tests use the separate delivered Spindle archive
L1-6092. They check the five-mode exponential, the two
orders, the turn bounds, the field from the opposite
endpoint and the counts under every omission on a small
example. The [Lean checks](Contact.lean) cover finite
algebra. They leave the analytic estimates and the
statistical assumptions to the [derivation](METHOD.md).

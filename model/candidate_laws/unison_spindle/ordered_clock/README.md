# Do the hands move on each leg of the return?

**Yes on both trips in this Spindle experiment.** Receivers
0 and 319 can place whole hand readings inside each of four
intervals. On 96 fresh repetitions they resolve motion on
all four. A control that stops the free turn during repair
leaves every lower bound at zero.

**Can those readings give a time to every meeting?** The
return leg from B37 to A41 contains a single complete hand.
Splitting the leg at B38 leaves neither part with a complete
reading.
The measurement over the whole interval is positive. Its value
cannot be the difference of timestamps for every pair of
meetings. A [second analyser](DETECTOR.md) places some of
the motion by the intervening contact, given its calibration.
Other clocks and ways of interpolating remain open.
The final law remains open.

[Plan](PLAN.md) · [Derivation](METHOD.md) · [Results](results.json)
· [Signs](signs.csv) · [Upper limits](extent.json)
· [All enclosed hands](counts.csv) · [Tests](test_ordered.py)

## 1 · What is timed?

The [16 controlled settings](../contact_echo/CROSSED.md)
at L2-4286093 establish the correspondence of two launches
with two responses. Call the first comparison of 7 with 6
in a report A and the third comparison of 78 with 66 B.
The numbers label local reports from zero. On setting
1110 the transaction responses follow these orders.

* A22 affects B37, where a choice affects A41.
* A27 affects B35, where a choice affects A38.

The later launch reaches B first and returns first. The
readings concern changed transaction inputs. An analogue
response can come earlier. No independently moving object
is identified by this correspondence.

Use the same preparation for all clock measurements. The
two receivers compare the shared contacts. Each home orders
its contacts and private closes. Keep a hand only if both
its reset and its final reading fit between the named events
in that order. A hand can cross to another home. Its
reading can start the next hand in the chain. Its route can
differ from the route that carries the changed transaction.

## 2a · How much motion do the signs require?

Compare the positive sign probability on repetitions with
the prediction for a stopped hand undergoing the same port
pulses and carries. Their angular separation is a lower
bound on free rotation in the [specified instrument](METHOD.md).
Add the angles for a chain of successive complete hands.
Denote by D the greatest sum over such chains between the
two named events. Its units are radians of statistical
separation. Several signs may enter a sum.

The [reader](order.py) chooses one chain using just the
settings and the two predicted probabilities at each
reading. A [second algorithm](check.py) passes lengths
between meeting partners and finds the same optimum.
The two probability calculations agree within
$4\times 10^{-11}$. Count each delivered sign once per
repetition in its law.

### Fresh repetitions

The table gives simultaneous intervals for D, rounded
outward. The first count is how many complete hands fit.
The second is how many the prediction selects in sequence.
The two laws choose the same chains on this preparation.

| Interval | Eligible | Selected | Spindle | Loom |
| --- | ---: | ---: | ---: | ---: |
| A22 to B37 | 115 | 14 | [1.853, 5.476] | [0.608, 4.399] |
| B37 to A41 | 1 | 1 | [0.024, 0.402] | [0, 0.371] |
| A27 to B35 | 34 | 7 | [0.989, 2.921] | [0.352, 2.436] |
| B35 to A38 | 2 | 2 | [0.451, 1.125] | [0.095, 0.791] |
| Launch separation A22 to A27 | 8 | 4 | [0.397, 1.460] | [0.054, 1.148] |
| Relay separation B35 to B37 | 1 | 1 | [0.133, 0.494] | [0, 0.307] |
| Return separation A38 to A41 | 2 | 1 | [0.235, 0.614] | [0, 0.374] |

The table uses 96 repetitions of each law. In 48 more
settlements the [control](settle.mjs) replaces Spindle’s
free turn by the identity during repair. It keeps the
same readings of loads and fields, the same firing mask
and the ordinary delivery rule. All seven lower limits
on these controls are zero. No test establishes exact
zero from finite samples.

**Uncertainty.** The [lower limits](bounds.py) use a
one-sided binomial test for one hand and a joint likelihood
bound for longer chains. Allocate 0.001 per chain on two
laws for fresh and combined readings and one stopped
control, 0.035 altogether. The [upper limits](extent.py)
are a follow-up to the lower limits. Use all 159 hands
enclosed by A22 and A41 on each law. Form simultaneous
two-sided exact binomial intervals with total risk 0.01
over 318 probabilities. Take each angle at its largest
possible separation from the stopped prediction and
maximize again over chains. Every native prediction fits
its individual interval. These upper limits apply to D.
Extra angular motion can be invisible to the signs.

The independent repeats vary hand detector draws, with
all other settings held fixed. They measure probabilities
on this particular preparation. They do not measure how
often such returns occur on different spheres. The tests
assume the stated independent draw law. The [station
comparison](../contact_echo/INTERVALS.md) used some signs
from the older 192 repetitions. The combined 288 give
lower bounds of 2.043, 0.055, 1.120 and 0.568 on the four
Spindle legs. Loom gives 1.011, 0.041, 0.508 and 0.213.
The fresh results above stand separately.

## 2b · What follows for a shared clock?

**The longer trip is distinguishable.** Complete chains on
successive intervals concatenate. The difference between
D on A22 to A41 and on A27 to A38 therefore includes at
least the two outside separations at A. It is at least
0.632 radians on the fresh Spindle repetitions. The same
argument on the outward legs gives at least 0.530 radians,
using the separations of the launches and of the relays.
The return legs alone lack that nesting. These bounds use
no common phase origin. A uniform speed cap on the hand
in some independently calibrated time would convert these
outside readings into lower bounds on duration differences
in that time. The [clock comparison](../contact_phase/README.md)
leaves the conversion open.

**Where additivity fails.** On the first return, home 66
resets at the close following B37. Its hand gives the sign
at 78 after B38. There are 36 positives in 96 Spindle
repetitions against a stopped probability of 0.20974
to five decimal places. This is the only whole hand in
B37 to A41. The [order check](extent.py) locates B38
strictly between its reset and read. The two shorter
intervals B37 to B38 and B38 to A41 contain no complete
hand. Both have D equal to zero by definition. Additive
timestamps matching both zeros would force zero over
the whole interval, contrary to its positive lower bound.

A clock giving only inequalities can accommodate the
ordinary reading. With this reading alone one can assign
the entire separation before B38 or after it, or split it
in any proportion. Both endpoint comparisons are preserved.
The [finite proof](Ordered.lean) covers the order inequalities
and the contradiction for equality. Choosing between
allocations requires more information about the hand.
The [changed analyser](DETECTOR.md) tests the two sides
of B38 on separate preparations. The experiment
gives no absolute duration, range or gravitational rate.

## Replay

Use the [crossed settings](../contact_echo/CROSSED.md#replay)
as `temp/control` and the [earlier hands](../contact_echo/INTERVALS.md#replay)
as `temp/hands`. Use a clean [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
at the revision in the results as `$LDC`. The [generator](panel.py)
runs 240 full settlements to consent, each with a byte replay.
The [study](study.py) checks both deliveries, the matching
transactions and field files, every trigger and the draws
through report 47. The digest for each sample takes the
raw manifest digests in repeat order, Spindle then Loom
when paired. The control has its own digest.

~~~sh
p=model.candidate_laws.unison_spindle.ordered_clock
python -B -m "$p.panel" temp/ordered "$LDC" --workers 4
python -B -m "$p.study" temp/control temp/hands temp/ordered --workers 4 --table temp/signs.csv --out temp/results.json
python -B -m "$p.extent" temp/control temp/ordered --workers 4 --table temp/counts.csv --out temp/extent.json
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/unison_spindle/ordered_clock
lean model/candidate_laws/unison_spindle/ordered_clock/Ordered.lean
~~~

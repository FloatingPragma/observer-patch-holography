# A load-preserving phase reaches two detectors

**Home 110 distinguishes settings that give identical contact
words, appointment orders and closing meters.** This is a
prediction of a quantum hand model on one finite preparation.
A general classical memory model remains possible.

[Plan](PHASE_PLAN.md) · [Predictions](prediction.json) ·
[Results](phase.json) · [Independent audit](test_phase.py)

## 2a · Predict a sign without using prior or future signs

The exploratory comparison of masks 0 and 4 on L2-1552002 showed
the same 21 active labels of load words and appointments. The
third offer direction at edge 310 reversed. The only differing
active sign was at 110 on its write 4. That observation selected
the instrument. It is excluded from the new probability test.

At 105–107 the third comparison on write 3 has equal inputs,
word 40. Let $z=(l-h)/\sqrt{12}$ for the two measured opening
offers on this edge. Fix all other offer draws and preserve
their mean on the selected edge. The law supplies the port
turn, two-frequency clock step, detector calibration and reset.
The [forecast](predict.py) takes a prior delivered packet,
uses the orders, words and offer differences through 4, and
reconstructs transport by the loop recurrence. It never reads
a detector answer, stored amplitude, or hand stream. It evaluates
each proposed turn on this common protocol. These are conditional
predictions using the known fourth-write contacts. An observer
given only the first three writes lacks parts of the protocol.

At 110 let a and b denote the two detector components in the
effective model. Predict a positive sign with $|a+b|^2/2$. The
dephasing control uses $(|a|^2+|b|^2)/2$. Two further controls
maximize the likelihood over one probability for all settings
or one per winning direction. This tests whether a detector needs
more information than the winner.

## 2b · Results on fresh signs

Each of 1,280 [executions](phase_view/manifest.json) starts
at initialization, with a fresh independent hand stream. The
full non-hand record digest with only the two manipulated offers
covered was identical throughout. Every measured sign is from
the final delivered record. At 110 the interval between the third
and fourth active labels is $\pi/(6\log3)$ on the modular reference.

| Phase | Predicted positive fraction | Observed positives out of 128 |
|---|---:|---:|
| Original +0.54644 | 0.0441 | 10 |
| Reversed −0.54644 | 0.0678 | 13 |
| −7π/8 | 0.1592 | 21 |
| −5π/8 | 0.2301 | 23 |
| −3π/8 | 0.1535 | 21 |
| −π/8 | 0.0545 | 3 |
| +π/8 | 0.0413 | 7 |
| +3π/8 | 0.0418 | 4 |
| +5π/8 | 0.0052 | 0 |
| +7π/8 | 0.0329 | 4 |

No individual binomial test failed its 0.005 threshold. The
original pair alone is unresolved (two-sided Fisher 0.663).
The fitted common rate, fitted winner rates and fixed dephasing
control lose by log likelihood differences **30.765, 13.858 and
23.997**. All exceed the registered $\ln60$. For a fixed null
in each class the likelihood ratio with the maximum null in
the denominator is bounded by the ratio against that particular
null. Each threshold therefore costs at most 1/60 in type-I error.
These results compare the specified models. Passing a goodness
check does not uniquely identify the dynamics.

A second implementation uses explicit matrix exponentials and
the archived inputs. It verifies the 935 active signs per history
against their independent thresholds, all 1,196,800 decisions.
For one history per setting it also rebuilds the final deliveries.
This computational check is separate from the statistical test.
The thresholds are withheld from the prediction.

## How far does the change go?

[Follow-up plan](REACH_PLAN.md) · [Paired receipts](reach_view/manifest.json)
· [Paths and results](reach.json) · [Lean bound](Reach.lean)

**1 · Substrate.** After the shared links are initialized, changing
one offer contrast while keeping its gain fixed leaves all subsequent
loads, appointments, meter centres, link updates and trigger masks
fixed under common draws. The [current update](../../unison_shuttle/law.py)
uses the prior link and measured gain. The [hand interaction](../../unison_loom/law.py)
can change the two hands at that contact. Each later operation
turns individual hands and may exchange them. No operation makes
a second copy of a changed hand. A triggered read resets the hand
whether or not its sign changed. A differing hand can therefore
alter at most one fresh sign before its influence ends.

`Thread.Reach.terminalPair` proves the bound given the common
permutation, turns, read masks and random thresholds. Include
private seal measurements. Do not count the manipulated offers,
their journal copies or changes in the commitment chain as new
detector outcomes. Changing a gain or a link initialization
takes the test outside this proof.

**2a and 2b.** From the words on this fixture the hands at 105
and 107 move to 110 and 104 on 4, where both are read. A
no-transport control instead predicts 105 and 107 on 5. On
24 independent streams shared within ten settings, 12 groups
had at least one sign change. Nine groups changed only 104, two
only 110 and one changed both. All 12 exclude the stationary
control. Among 1,080 within-group pairs, 842 changed neither
sign, 230 changed one and 8 changed both. Nothing changed outside
the two predicted addresses, including at the seals. Pair counts
within a stream are dependent. The [check](test_followup.py)
also compares the model probabilities before drawing any sign.
Private seal signs for the whole sphere are a simulator audit.
The named recipients include both changing homes.

Thus a phase effect is accessible through later measurements.
In this test it cannot alter a measured range made solely from
unaffected contacts. A spacetime account using the changed signs
themselves would need an independent prediction for a further
measurement.

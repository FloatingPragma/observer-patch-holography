# Can a local comparison select the sign and the surviving hand?

An [archived memory experiment](../README.md#spindle-contest) on Unison Spindle.

**Two independent proposals give the sharp probabilities and the
conditional update on a single hand, even for the four-dimensional
negative outcome.** The proof assumes a complex register, a
marked reflection and isotropic proposals. The executed detector
has only two settings. The complete measurement domain, joint
quantum preparations and physical proper time remain open.
This is a candidate instrument. The final law is unknown.

[Plan](PLAN.md) · [Derivation](DERIVATION.md) · [Measurements](measured.json) ·
[Clock comparison](clock.json) · [Scorecard](SCORECARD.md)

## 1 · Substrate

[Spindle](../../candidate_laws/unison_spindle/README.md) resets its five-mode hand
after each sign. [Spindle Projection](../spindle_projection/README.md)
keeps the measured component and uses a probability sampler.
[Rays](../../archived_laws/rays/README.md) derives a binary transition from a
competition of directions. Here the competition takes place in
the smallest complex space containing the incoming ray and
its reflection. The measured component can then survive a move.

At every read, including delivery, propose two isotropic
orthogonal pairs of rays in that space. The proposal nearest
the incoming ray wins. Of the two eigenlines of the reflection
within that space keep the one nearest the winner and record
its sign. A one-dimensional space has only the certain answer.
The [implementation](contest.js) uses the lengths of the two
components as coordinates in the plane. It compares distances.
It never compares a uniform random number with the desired
probability of a positive sign.

For a proposed count of $k$ independent pairs the error near
a certain answer scales as the angle to the power $k$. Only
two give the sharp law over every angle within this class.
The [proof](DERIVATION.md) applies to ideal draws. Finite
seeds make each run reproducible. The [control](generate.py)
uses only the first pair and consumes the same draws.

## 2a · Observer measurements

Each arm settled 64 complete level 2 preparations with seeds
42131002 through 42194002 at stride 1000. Each produced 5,072
active reports. Ordinary histories matched across arms. Homes
0 and 319 recovered the records. The [reader](measure.py)
conditions on ordinary contacts, transported links and
previous signs on the tested arm. A copy adds no new trial.

| Arm | Report | Signs | Positive | Two pairs expect | One pair expects | Log advantage of two |
|---|---|---:|---:|---:|---:|---:|
| Two pairs | First | 9,794 | 2,644 | 2,717.3 | 3,195.1 | 243.58 |
| Two pairs | Second | 7,684 | 1,790 | 1,763.9 | 2,236.3 | 171.55 |
| One pair | First | 9,794 | 3,090 | 2,717.3 | 3,195.1 | −281.77 |
| One pair | Second | 7,684 | 2,240 | 1,806.2 | 2,269.5 | −237.89 |

Every row clears $\log(1000)$ in its predicted direction.
Among hands that moved on report one, yielded a negative
and were read again on report two, the advantages are 78.25
on 3,229 trials and −101.99 on 3,032 trials respectively.
These trials are already included in the second rows.

Could a fixed measurement of the four remaining modes followed
by a new preparation reproduce the two-pair response? The
[weighted count bound](../spindle_projection/METHOD.md#which-replacements-are-excluded)
gives an upper mean of 5.97 plus a sampling allowance of 7.70
at error 0.001. The readers find 22.01 against 21.50 expected.
This excludes the tested class under the prescribed detector,
input and transport model. A device with independent access to
the entire earlier history could compute the forecast. This
comparison alone cannot distinguish equivalent implementations.

## 2b · What can the receivers time?

The [additional plan](TIME_PLAN.md) uses the first positives
followed by a first further read two to five turns later.
There are 633 such readings in the two-pair arm, with 147
positive against 137.82 expected. Another 1,203 arrive
immediately and 516 have no later reading by the cutoff.

Allow any fixed output state per detector parity after the
positive. The [wait test](../spindle_projection/WAIT.md)
finds 8.26 against an upper mean below 0.001 plus 5.70 for a
stopped hand and 7.92 against an upper mean below 0.001 plus
5.66 for a hand turning only at its next read. These separate
tests use error 0.001 under the conditional draw model.

The retained dimensionless step is 0.1539 to 0.4696 on
$[0,\sqrt{1/2}]$. The two [field meters](../../candidate_laws/unison_spindle/relative_orientation/STEP_PLAN.md)
on the same ordinary histories give 0.3047 to 0.3706 on the
positive branch. The hand comparison has zero power at the
declared step by construction. The excluded alternatives
are informative. Interpreting a turn as elapsed time still
requires independent calibration against travel and delays.
This evidence supplies neither a particle identification
nor a mass.

## Reproduce

Use the repository dependencies, Node 22, the [pinned
Collider](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72)
and a new panel directory. The private copies use Spindle's
wire format and identify the law by folder and kernel hash.

~~~sh
m=model.candidate_laws.spindle_contest
python -B -m "$m.generate" "$LDC" "$PANEL"
python -B -m "$m.replay" "$LDC" "$PANEL"
OPENBLAS_NUM_THREADS=1 python -B -m "$m.measure" "$PANEL"
OPENBLAS_NUM_THREADS=1 python -B -m "$m.clocks" "$PANEL"
python -m pytest -q model/archived_laws/spindle_contest
~~~

Compare each arm's manifest and kernel hashes with
[the receipt](measured.json). The independent [Python replay](replay.py)
uses sphere coordinates for the competition and shares the
portable field arithmetic. It reproduces both arms through
every seal. The [tests](test_contest.py) compare complex
proposals under changes of frame and independently integrate
the angular law.

# Can the two-band readings tell a growing ball from a flat one?

**Homes 0 and 319 can predict a limited menu of one another's
readings in either description.** On sixteen fully settled Spindle
spheres a flat ball and a curved ball with increasing proper volume
give the same conditional predictions for 62,976 projected readings.
The two descriptions disagree about an interior clock and about
the focusing of a light beam. Neither of those measurements was
delivered. The agreement extends to the specified Gaussian quantum
detectors. A classical field gives the same means.

**A third angular band breaks the proposed continuation.** The seven
directions resolve two different responses under the calibrated
drive. Even an arbitrary common frequency misses the pooled readings
on an independent panel. Leaving the magnetic drive free removes
that distinction at this resolution.

**A normal derivative would distinguish the interiors.** Giving the
second electric meter that job with fixed calibration rejects the
illustrative growing profile. Both meters agree with repeated
measurements of the boundary value. The hypothesis that either
reads depth needs an independent calibration.

[The field and the gravity test](INTERIOR.md) ·
[The frequency test](BANDS.md) ·
[What a charge can tell a clock](DISTANCE.md) ·
[Design and follow-ups](PLAN.md)

## 1 · Which repairs produced these records?

The [generator](generate.py) executes [Spindle](../law.py) on the
whole 320-home sphere. Its [ordinary interaction](../../unison_loom/law.py)
compares both electric readings, runs the actual repair, updates
the links and hands, writes the journal and completes delivery.
The forward sweep uses the Collider's `docs/arc/kernel/sphere.js` at
`1510d6f5e11f963990f80451bf813f30eab4ccac`. A second legal order
checks both endpoints at every sweep. The [Python replay](replay.py)
independently executes the Python sweeps and checks every home file,
meter array and version array against the Collider runs on the
generating platform. Both executions use the same Spindle physics.

| Full histories | Selection on the initial draws | Active writes summed over runs | Observers |
|---|---|---:|---|
| [Neutral](neutral/manifest.json) | First eight nontrivial equal vacancy and double counts starting at 721093 | 1,725 | 0 and 319 |
| [Check](check/manifest.json) | All eight seeds 730093 through 730100 | 899 | 0 and 319 |

[The replay](replay.json) checks 663 strict repairs. Keep all 16
stops, including the 605-write history. The [reader](radius.py)
checks the file digests and identical deliveries to both receivers.
Each history has 320 seals on the same active record. Each recipient
can form the comparisons after delivery. The repeated copy counts
once. The two executions and the seals test these schedules and
records. They do not prove invariance under every possible service.

**2a · Whose clock?** Index measurements by each origin's active
writes. The free Spindle hand uses a low turn of $\pi/6$ per write.
The supplied modular reference converts this to $\pi/(6\log 3)$.
The field uses $h=1/3$ per write in its oscillator coordinates.
A common label for the spatial sums is a comparison convention.
The synchronous chart in the ball test is a hypothesis about those
labels. A receiver need not have the reports at the originating
write. Pooling across spheres is an external test.

**2b · What is shared?** The receivers can match transactions,
partner order and successive local records. A candidate chart must
allow those dependencies. The ball puts stations on its wall and
uses nonlocal modal instruments. Either receiver can calculate this
field from its copy. The construction gives neither a measured
distance into the ball nor a full sky of depths centred on each
receiver. There is no inference to an expanding universe, a source
of gravity or a particle spectrum.

## Reproduce

Run from the repository root with NumPy, SciPy and python-flint.
Regeneration also uses Node and the Collider checkout. The two
destination directories for generation must be absent.

```sh
mod=model.candidate_laws.unison_spindle.dipole_clock
python -m "$mod.generate" ../large-defect-collider /tmp/spindle-neutral
python -m "$mod.generate" ../large-defect-collider /tmp/spindle-check --check
python -m "$mod.replay"
python -m "$mod.read"
python -m "$mod.paths"
python -m "$mod.radius"
python -m "$mod.early"
python -m "$mod.directed"
python -m "$mod.pair"
python -m "$mod.sampling"
python -m "$mod.split"
python -m "$mod.validation"
python -m "$mod.wall"
python -m "$mod.bulk"
python -m pytest -q model/candidate_laws/unison_spindle/dipole_clock
```

Use the stored integers to verify the distance bounds. A new solver
may find different certificates. [Tests](test_dipole.py) check
the raw journal, a different harmonic calculation, a full probe
covariance and the validation scores. The [Lean file](Wall.lean)
checks the stated algebraic implications. The differential geometry,
noise assumptions and numerical results are separate arguments.

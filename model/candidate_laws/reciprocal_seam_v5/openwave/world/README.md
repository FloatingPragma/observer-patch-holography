# OpenWave measurements inside the v5 holographic world

[One more exterior bit](fork_capacity.md) changes the capacity required on the same five-home experiment. The restricted primary count cannot account for every later record at unchanged area.

**Which world?** The 3+1D field under study is the one observers
reconstruct holographically from their records on the settled sphere.
The [Collider's Holographic world](https://ldc.floatingpragma.ai/v5/?mode=world)
and the [official reconstruction](../../research/holography/README.md)
use those records. A detector is a question an observer can answer
from a local reading or a specified comparison. A clock counts that
observer's written records or a calibrated modular interval. Spacetime
describes how observers match the events they share.

Name the receiver, event, reading and control. Distinguish recorded
sphere or slice histories from prepared follow-ups at reconstructed
locations. State when a follow-up supplies a detector, a new start or
an isolated route. Only the observations and implications established
on that preparation enter the physical assessment. A displayed
coordinate alone gives no proper duration, area or curvature.

**2b · Shared records.** Each of seven receivers can use its own
opening count and three relative coordinates to recover the opening
counts of the other six at every one of the 41 origins used here.
**2a · Later experiments.** The same origin names carry further
colour, charge and phase measurements on explicitly prepared copies.
The opening time is never used as a duration for free motion.

[Official RER reconstruction](../../research/holography/README.md) ·
[Collider Holographic world](https://ldc.floatingpragma.ai/v5/?mode=world) ·
[Source records](origins.json) · [Observer comparison](views.json)

[Play the twelve charge comparisons](https://ldc.floatingpragma.ai/v5/?mode=world&view=replays&study=third-observer) ·
[Registration, clocks and forecasts](../row_04/FIELD.md) ·
[Direction test](https://ldc.floatingpragma.ai/v5/?mode=world&view=replays&study=three-directions) ·
[What selects a plane](../row_04/FIELD_RANK.md)

## One count and three coordinates

Use the [published v5 run](../../cloud/receipts/level202-r13952/manifest.json)
`20261216-v5-r13952-02`, Level 202 radius 13,952, seed 2026120202,
shot zero, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [bounded extract](records.py) reads the sorted joint report at
each origin, with the file positions and the full join's registered digest.
The seven receivers are C (observer 0), A₀, A₁, A₂, B, B⁻ and B⁺
in [this order](../../research/holography/receivers/stream.py).
The 41 origins include all primary predecessors of the colour pair,
the central stations and the ten occupied guide sites. Nine were also
in the Collider's 9,340-row display sample when checked. The other
32 come directly from the same shared records.

For each of the [original and wide lifts](../../research/holography/receivers/glue.py)
subtract each observer's own anchor. With relative components $x$
and direction $a=(1,1,q,1)$, $q=1$ or 2, display the last three entries
of $b=x-x_0a$. Use just these entries, $b_0=0$ and that receiver's
count $t$. The first four receivers recover
$x_0=\min_i (t-b_i)/a_i$. The other three use
$\max_i(-t-b_i)/a_i$. Each restores the anchor and takes maximum
absolute differences to the seven anchors.

[The replay](frames.py) checks **1,148 inversions and 8,036 counts**.
The [Collider reader](verify_ldc.mjs) separately applies its own
`position` and `recover` to the same extended selection. All agree.
These checks recover matched reports, including ones used to construct
the charts. They give no independent prediction of unseen reports.
The experiments use a separate continuing clock for the later outcomes.

## What can be read from the projection?

* **[04](../row_04/README.md).** At F and A a named tag at A gives
  0, ½, 1, ½. Pooling the two homes by the original projected location
  gives 1, 1, 1, 1. Changing the common direction separates the homes
  again. Both results hold in the wide chart too. The two holders'
  records distinguish them on all four charts. In a separate direct
  echo test, the sender sees the return one additional active visit
  after its first completed contact. A bright point alone cannot show
  the motion.
* **[13](../row_13/README.md), [14](../row_14/README.md), 15.** Four
  pairs on the ten-home guide agree even in all seven opening counts.
  A holder can locate the centre and compute the **radial** sums below
  despite that loss. Left and right still require the named readings.
  Rest energy has no unique calibration from these observations.
* **[23](../action/README.md).** Keep the receiver and its two end
  calibrations fixed. The eighth local return distinguishes the joint
  electric term. The record count does not independently vary the
  physical length of a probe.
* **[30](../row_30/README.md).** The receiver at 1597150790 occupies
  a distinct location within the 12-site prepared guide on every chart.
  Its binary detector readings recover the two gaps and the signed wave
  measurements separately. Isolation matters. A distinct site on this
  guide need not be distinct in a larger view.

## A radial prediction that survives the four ambiguities

On the [held nine](../baryons/GUIDE.md), subtract each receiver's
earliest opening count in that sample from its nine counts. Without using
charges, pair coordinates or path order this gives the shell numbers.
In path order they are 4,3,2,1,0,1,2,3,4. Compare with half the absolute
difference of the two independently measured endpoint lags, in visits
after each endpoint's first contact. All 63 values agree. The result
uses the joint mirror and return records. The sender's first contrast
can in general vanish. We checked it separately for this calibration.

[Summing the terminal charge means by those radii](shells.py) gives
the following values in units of the declared charge. The two estimates
agree with summing by path positions to within one last stored digit.

| Preparation | Centre | Shell 1 | Shell 2 | Shell 3 | Shell 4 |
|---|---:|---:|---:|---:|---:|
| N | +0.008564 | −0.239672 | −0.299705 | +0.149821 | +0.380992 |
| P | +0.152114 | +0.173607 | −0.033060 | +0.253451 | +0.453888 |

Exchanging a centre and neighbour label preserves total charge and
reverses the N core sign. Summing the centre and first shell also
reverses it. The charge result is retrospective and depends on the
aperture and launch. The [contact radii](RULER.md) are stronger. At
all ten homes, including the companion, each receiver gives a lower
bound met by an actual walk. [The proof](Radius.lean) allows every
exterior path. A different ruler needs an independent calibration.

## Which field readings resolve motion?

* **[A cycle hidden from individual readings](CLOCK.md).** Two holders
  with identical opening counts can tell which of four stops they share.
  Two paired rates distinguish all eight combinations of preparation
  and offset. Shuffling the copies loses the clock.
* **[A prediction from the field](FIELD.md).** Two cuts per shot recover
  the [central comparison](PAIRS.md). The decoded readings predict
  the centre charge after recording one bit at any of ten thresholds.
* **[A gravitational control](METRIC.md).** Even granting ideal clocks,
  equal shell areas and matched light travel at these stations, a family
  of compatible geometries predicts different radial accelerations.
  A measured source needs a theorem relating it to a physical response.

[Two local records](FORK.md) predict the source variation on
a five-position release. [A signed late inference](fork_current.md)
survives where a positive sum of action terms fails.

## How could observers test entropy balance?

On the separate fifteen-home panel [a second visit](STRESS.md)
distinguishes two preparations with equal mean work and equal return
at another receiver. [All 98 matched pairs](DETECTOR.md) give the
same sign. Four other electric readings identify which entropy response
to predict. On the same registered route, keeping only
[outside reports](EXIT.md) distinguishes them too. The sign of the
exit difference changes with survey duration. A geometric interpretation
must explain which reading calibrates physical volume.

## Replay

From the RER root with project dependencies, run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.world
python -B -m "$p.frames"
python -B -m pytest -q -W error -o consider_namespace_packages=true --pyargs "$p"
~~~

With the Collider checkout adjacent to RER, compare the actual world
reader. This needs no write to the Collider. The reader used in this
check had SHA-256 `e07d43a9a166736b5a6e81063b9bbf0a3f65643fbb0034357319b4185da3e7b5`.

~~~sh
python -B -m "$p.export" | node model/candidate_laws/reciprocal_seam_v5/openwave/world/verify_ldc.mjs
(cd ../large-defect-collider && node tools/verify-v5-world.mjs)
~~~

With the local join mounted, `python -B -m "$p.records"` repeats the
bounded extraction. It does not hash the entire join. The official
[full replay](../../research/holography/receivers/README.md) checks
the full file separately.

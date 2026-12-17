# The velocity of a released single, in metres per second

**2a · Two panels of observers read one velocity on their own clocks.** A neutral single released at the end of a line of the settled Level 4 sphere moves, on average, at **0.48991 ± 0.00023** of the greatest speed that the same release allows. On the definition of the metre that is **1.4687 × 10⁸ m/s**, with a sampling error of 7 × 10⁴ m/s. Across sixteen lines of the same sphere the ratio is **0.515 ± 0.023**.

[Calculation](velocity.py) · [Readings](readings.json) · [Checks](test_velocity.py) · [Release rule](../../../../../SPEC.md#release-and-detection) · [Lean theorem](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean)

The [charged release and its measured frequencies](recoil/README.md)
use the same line and stops. A negative mark matches the neutral
motion when the two sides of every exchange have equal electric cost.

## Preparation

The wiring, enrollment and sealed priorities are those of the archived [complete Level 4 sphere](../../../../../README.md#four-complete-spheres), release `20261203-electric-seams-v1`, seed 2026120113, archive SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593` ([pins](../../../../../preparations.json)). The line is a shortest path of 95 enrolled contacts from home 3584 to home 1024 of the largest connected set of enrolled contacts. Its sealed priorities place each contact in one of five sets, which repeat in order. The stocks on the line are prepared by hand: a neutral upper single (label 4) at home 3584 and vacancies at the other 95 homes. The exterior is held. The release is the [registered one](../../../../../SPEC.md#release-and-detection), with rate π/4 and the electric price E²/108.

## Observers, clocks and ruler

**Panel P** is the 96 homes of the line. Each asks whether the single is at it. A home appends one record at every count from release, a wait included, and counts them.

**Panel Q** is the 95 contacts of the line and the launch home. A contact asks only whether the single is on it, at either end. It counts its own services, one in each period of five counts.

Every question at every stop uses its own 10⁶ fresh copies. The stops are the ends of periods 5 to 43, that is counts 25 to 215 on P's clock and services 5 to 43 on Q's. They end before the release could reach within eight homes of the far end.

**Ruler.** Version r of a home journal holds exactly the homes within r enrolled contacts ([Consensus.lean](../../../../../Consensus.lean)). On a shortest path, home j first holds the origin of the launch home at version j. That count is the ruler.

## The theorem and the reading

[`reconstruct`](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean) takes two panels, each with a sharp calibration D, its right inverse B and its readings Y. It proves that each panel's weights W = YB are the only ones with WD = Y. If one panel's weights predict the other's raw readings, both panels hold the same weights. Their velocities of the mean then differ exactly by the ratio of their tick lengths. All three statements are tested here.

| Reading | Value |
|---|---|
| Held prediction of Q's raw readings from P's weights | χ² per cell 1.053 over 1,622 cells, largest deviation 3.5 standard errors |
| Velocity of the mean, panel P | 0.188963 ± 0.000089 homes per count |
| Velocity of the mean, panel Q | 0.94483 ± 0.00097 homes per service |
| Ratio Q / P | 5.00004, against the tick ratio 5 |
| Exact velocity without sampling | 0.189017 homes per count |
| Greatest speed of the release on the same counts | 0.385709 homes per count |
| Velocity over greatest speed | 0.48991 ± 0.00023 |

The survey half of the theorem needs a table of ranges of rank three. A line gives rank one, so the velocity here is a velocity along the line. Its direction in a reconstructed space of three dimensions needs a survey of three independent directions on the same records.

## From a ratio to metres per second

The greatest speed is read from the sealed order alone. After each count the farthest home the launch can influence moves on by one when the next contact of the line serves in that count. Every placement beyond it has probability zero; the checks find less than 10⁻²⁸. The velocity of the mean and the greatest speed are read on the same ruler and the same clock. Their ratio contains neither the length of a ruler step nor the duration of a count.

The metre is defined by fixing the speed of light at 299,792,458 m/s. Identifying the greatest speed of the release with the speed of light gives the value in metres per second. That identification is the premise of this conversion. The [one-speed theorem](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) identifies the greatest speed of the shared causal order with the speed of light, and the release order is a causal order of the same kind. No cell area, Level 202 or Newton's constant enters.

## Controls

| Comparison on the same line | Mean position after 215 counts | Speed over the second half of the stops |
|---|---:|---:|
| Neutral upper, released | 42.70 homes | 0.1948 homes per count |
| Charged lower (label 5), released | 1.12 homes | 0.0006 |
| Neutral upper, placement recorded at every count | 7.04 homes | 0.0192 |

A charged single writes its charge on every link it crosses and pays E²/108 on each of them at every count, so it stays near its launch. A single whose placement is recorded at every count performs a classical random walk: amplitudes do not add, and the mean spreads like the square root of the count.

The order sets the speed. With the order of the line reversed the ratio is 0.503. On a regular order of two alternating sets the mean moves at exactly half the greatest speed: 0.49998 on 299 contacts. On a staircase of three sets the ratio is 0.416.

## Sixteen lines on each sphere

| Sphere | Lines | Contacts per line | Velocity over greatest speed |
|---|---:|---|---|
| Level 3 | 16 | 44 to 48 | 0.504 ± 0.064 |
| Level 4 | 16 | 86 to 93 | 0.515 ± 0.023 |

Each line is a shortest path from a home drawn with seed 1 to a farthest home, read without sampling. The spread comes from the different sealed orders of the lines. The shorter lines of Level 3 leave fewer stops after the opening transient.

## What the reading leaves open

The stocks of the line and the launch are prepared by hand on the settled wiring. A launch in the middle of a line sends three quarters of its weight through the contact that serves first, so the velocity of the mean belongs to the launch together with the order. The reading identifies no particle and assigns no rest energy. That the single starts to move by the law's own process, and that the greatest speed of the release is the speed of light, are the premises that the value in metres per second carries.

## Reproduction

From the repository root:

```sh
python -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.velocity.velocity --write
python -m pytest -q model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/velocity
```

The calculation is exact apart from the sampled panel readings, which use seed 2026121801. It runs in a few seconds.

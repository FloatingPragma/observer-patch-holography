# Does a released charge have a measurable radius?

**[Does the price change with wavelength?](../crossed_price/README.md)** With two controlled returns, changing how long a visitor waits on each side changes its next payment from 0.006944 to 0.131915. Keeping a private record of the intermediate charge gives 0.069444 in both schedules. Changing the incoming wave affects the approach. All 1,677 circulating modes have zero response on the crossing itself. The timing effect alone cannot establish a change in the interaction strength.

**Two charged probes see the change at a scale predicted by the charge locations.** Wait four records from release. With the charge spread over one bond, the joint probe retains 61.76% of its sharp-source interference power. With the charge spread over two bonds it retains **5.53%**. Keep the same probes and the same wait and reverse one phase sign. Both preparations now retain 100%.

The charge never changes sides after release. Ordinary electrical interaction turns the probe phases differently at the two possible locations. Finer resolution separates them. There is also a direct test of whether a classical lottery of the two locations explains all the records.

[Design](DESIGN.md) · [Joint outcomes](records.json) · [Results](comparison.json) · [Derivation and assumptions](PROOF.md) · [Scalar identities](Radius.lean)

## What happens between preparation and detection?

No switches or returns. Observers compare their own counts of continuing records under [c3 and c6](../../../SPEC.md#declared-construction). All field updates continue. Each of the six relevant links is a bridge. A circulating signal cannot change the electric reading there. The sharp charge distribution is stationary. Coherence measured by a later comparison can still change.

Use the three sites 290, 481 and 483 on the complete Level 4 sphere of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archived rank-23 service at 403–400 supplies the target opening. Reproduce its full column on fresh copies. Supply two additional strict preparations, the staging exchanges and the detectors. These are **simulated follow-ups**. The archive contains no such probe sequence.

1. Place the charged and neutral alternatives at 290–481, at 481–483, or at 290–483. On separate copies read the location and the signed bridge changes. Both answers have probability one half. The rms radii are 0.5, 0.5 and 1 in enrolled bonds.
2. Prepare two more charges with alternative locations 288–482 and 291–480. Each probe spans all three target positions. On a marked calibration copy, moving the sharp source one bond changes a probe phase by 0.166667 radian per record. This fixes the spatial phase gradient. Changing the registered action unit from 18 to 27 gives 0.111111 in a control.
3. After the wait, undo staging and compare the probes at two phase settings each. Same signs add the gradients. Opposite signs cancel them. Keep every location and every detector outcome. The table gives relative squared fringe amplitudes for one probe and the joint sum. The joint difference gives one throughout.

| Matched wait | Radius 0.5, one | Radius 0.5, sum | Radius 1, one | Radius 1, sum |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 0.972478 | 0.892944 | 0.892944 | 0.617619 |
| 4 | 0.892944 | 0.617619 | 0.617619 | 0.055337 |
| 5 | 0.836206 | 0.452138 | 0.452138 | 0.009163 |
| 9 | 0.535369 | 0.005004 | 0.005004 | 0.980085 |

The first half-power point is π/(4R) radians per bond. Doubling R halves it from 1.570796 to 0.785398. At four records the joint sum probes 1.333333 radians per bond. It falls between those two predictions. Changing the return circuit by moving a compensating colour onto the spare inner site leaves the powers unchanged. Moving the one-bond target by one site also preserves them. At 19 records the wider target's single-probe power returns above 99%. A permanent high-frequency loss would miss this revival.

## What if the charge simply picked a side?

It could give **every probe-only result** above. To distinguish it, let the target report a phase as well. On the wider preparation, after four records, a sum of two measured correlations is **1.236740**. Every mixture of separate target and probe preparations at detection has sum at most one on the calibrated joint reader. Privately recording the target location gives 0.618370. At nine records the unmarked result is 1.994990. This follow-up uses the same signed trials. It establishes a joint response of the dressed charge alternatives under trusted readout. It does not localize entanglement to bare matter.

## How far does this answer OW-23?

The [criterion](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127) and [reply](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) allow an onset measured by another mechanism. This gives an operational electric **form factor after release**. The charge's measured extent predicts the first loss in a distinct charged detector. The [earlier two-cut contact](../two_cut/README.md) needed repeated active mixing. Here preparation selects the separation, and the freely held target has no bright location transition. The electric cross-work per overlapping bond stays fixed. The spatial gradient is calibrated from a conditional phase in this circuit. No independent physical momentum, universal core size or change of the elementary coefficient follows. The same probe-only comparison remains compatible with a stationary distribution of sharp sources. No upgrade or submission on this evidence alone.

## Replay

From RER run with NumPy, NetworkX and the research Python environment. Use `--archive-only` for the deposited chart instead of checking the mounted manifest.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.released_radius
d=model/candidate_laws/reciprocal_seam/openwave/row_23/released_radius
python3 -B -m "$m.acquire"
python3 -B -m "$m.read" | diff - "$d/comparison.json"
python3 -B -m unittest "$m.test_radius"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Radius.lean")
~~~

| Receipt | SHA-256 |
| --- | --- |
| records.json | `ec13e7c3b434576f9998c4c900888dc22f1a6186a1e7680f2d674c7d83ca7ce4` |
| comparison.json | `8ffdb03146e61ec3a98b94c02092e58f2d76672390747d6c028664cff07fb1f9` |

The original design had SHA-256 `b9e99af157b4d78ba401fafb9cef318fdece158cee3582401e955b8440a4fbaa`. After acquisition we removed the link on “stationary bridge” to a separate draft and refreshed the file digests. The settings and recorded outcomes are unchanged.

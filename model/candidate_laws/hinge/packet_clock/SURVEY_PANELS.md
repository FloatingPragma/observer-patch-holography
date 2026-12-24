# Can separate groups recover the same sources?

[Geometry of the same stations](SURVEY.md) · [Plan](SURVEY_PLAN.md) · [Seven sources](survey_panel.py) · [Nineteen sources](rings.py) · [Direct check of ambiguities](range_aliases.py)

**Any three of six listeners reconstruct all nineteen source coefficients in this Hinge experiment.** Two disjoint groups recover the same coefficients and predict the other group's measurements. The spatial range table on these very sites has rank two after centring. Distinguishing nineteen sources and establishing three independent spatial directions are different tests. [Hinge](../README.md) is a candidate. The final law remains open.

## 2a · Calibrate the reader

For one home retain the ten filtered integer sums defined in the [range test](SURVEY.md) ending at local triples 10, 12, through 28. Here the preparation supplies the sample registration, original gain, settings and stable correspondence between releases. Each source is the repair of one tree side. A group concatenates the ten numbers from each member in the agreed order.

Let $D$ have one row per single-source calibration and one column per measured number. Let $Y$ have a row for each new release. For full row rank, reduce $[D\ I]$ over the rationals. A right inverse $B$ has zero rows outside the pivot columns of $D$. At the pivots take the corresponding rows of the reduced right block. Test

$$
DB=I,\qquad YBD=Y,\qquad YB D'=Y'.
$$

The last comparison forecasts a separate group's records, in its measurement units. It is checked without using its inferred weights. A fit alone can be misleading. A full-rank calibration makes $YB$ the **only** real weights reproducing the measurements when the fit holds.

These are the algebraic comparisons in the [surface panel](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean#L165). The rows here are preparations, the columns are signed filtered sums, and the reconstructed weights specify which tree sides changed. Applying the theorem to a physical history would also need the interpretation of the channels, the registered events and the clock. The [spatial test](SURVEY.md) fails the independent third-pivot requirement for these ranges.

**Why superposition holds here.** Distinct selected sides have disjoint endpoints. Settlement reverses exactly those tree sides because restoring the votes on a tree has a unique solution. Thus the settled signs agree with the undisturbed ones. The changes of the launch vector add. The packet step and the filtering are linear at fixed signs. All selected source homes and listeners occupy the same even sublattice, on which a change between the specified periodic frames has the same sign at every site. This cancels from the even transfer between them. The background is annihilated. Hence for any binary subset within this family the new readings are the sum of the measured calibration rows. The continuous extension is a linear calculation. Arbitrary real-valued deposits were never supplied to the law.

## 2a · Seven sources, one home

On 14130210 calibrate on the centre and the first ring. Give 4019, 4027, 3235, 3155, 3899 and 3891 only their own ten entries. On 14130212 run all 128 subsets. [Each observer](survey_panel.json) recovers all 128 masks. Each predicts all five other observers and the central control, for 4,608 directed vector comparisons. The comparisons reuse the same 128 releases.

| Last local triple | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Rank at each of the six homes | 1 | 2 | 3 | 4 | 4 | 5 | 5 | 6 | 6 | 7 |
| Distinguishable binary settings | 4 | 8 | 8 | 16 | 16 | 32 | 32 | 128 | 128 | 128 |

The last entry is necessary for arbitrary linear recovery. The discrete assignments are already distinct at 24. Across ten samples any two binary messages differ in at least three places, with equality attained. That allows correction of one erroneous filtered integer or two known erasures. One error in a raw packet could affect several filtered entries. The guarantee concerns the recorded filtered numbers. At 4095 there are only fourteen distinct records and rank two, including its response to a repair at its own side.

**A failure under another preparation.** Replace the source by the single tree side of one of the six off-axis listeners. All 36 individual fits pass, eight give binary weights, none identifies the absence of all seven original settings, and four vector forecasts still pass. On all twelve additional single sources of 14130213, two pairs agree on a false common explanation once each, 4027 with 3899 and 4019 with 3891. Thus even a second reader can leave a source assignment ambiguous.

## 2b · Expand the calibration and test disjoint groups

Use all nineteen sides in the [three-ring survey](rings.json). On 14130213 any one of the six listeners has rank seven, any two have rank fourteen and **every one of the twenty triples has rank nineteen**. This is a sharp bound on group size for arbitrary coefficients with these ten filtered sums. Any three missing reports can be tolerated. Two different real coefficient vectors must differ at four or more listeners because agreement at three would imply equality. Agreement at two occurs for some distinct vectors by rank fourteen. Thus one wrong whole report can be corrected by finding the vector consistent with at least five listeners. This is a classical linear code under the stated calibration.

Freeze 4019, 4027, 3235 as one group and 3155, 3899, 3891 as the other. On 14130214 test a blank, nineteen shifts of a five-element subset and the full set. All 42 directional tests give the correct binary weights and all thirty withheld filtered sums. Both groups reject each of the four further single repairs at 3143, 3159, 3199 and 3211. Those are tests against four specific alternatives. They cannot exclude every other preparation.

### Can two listeners distinguish binary assignments?

For a pair of listeners solve $D^T x=0$ with entries in $\{-1,0,1\}$. Every nonzero such vector is a collision between its positive and negative supports. Exact row reduction leaves five free entries for nineteen sources, so trying all $3^5$ choices suffices. For seven sources no pair has a binary collision. For nineteen sources [four of the fifteen pairs](blind_ranges.json) do. The other eleven distinguish every binary setting in the model. This last result is an implication of the measured linear transfer and the superposition proof.

[Replay both sides](range_aliases.json) of one collision per affected pair with seed 14130217. Each of the eight listeners sees identical unfiltered even sums through triple 30. A one-unit edit to the last word changes the filtered record. In the actual records, retaining the separate lanes already distinguishes the two alternatives at triple 4 or 12. The odd lanes also distinguish each pair. The failure belongs to the summed even detector. It cannot be used to exclude the richer instruments.

## Repeat the measurements

Run from the root of the repository.

~~~sh
python -B -m model.candidate_laws.hinge.packet_clock.survey
python -B -m model.candidate_laws.hinge.packet_clock.survey_panel
python -B -m model.candidate_laws.hinge.packet_clock.rings
python -B -m model.candidate_laws.hinge.packet_clock.blind_ranges
python -B -m model.candidate_laws.hinge.packet_clock.range_aliases
python -B -m pytest -q model/candidate_laws/hinge/packet_clock/test_survey.py model/candidate_laws/hinge/packet_clock/test_survey_panel.py
~~~

Each command uses the local Hinge Python implementation. The measurement programs apply the individual corner decisions and home reflections on the entire sphere. An independent array implementation repeats settlement and checks each release word by word. They share the screen and tree. These are new local measurements of the ordinary wave. Neither the signed question archive nor Collider supplied the readings.

[First survey](survey.json) hashes start with the pilot on each series and accumulate in blank then source order. The other SHA-256 values cover the pilot followed by each complete release in program order for the specified seed, using concatenated compact JSON arrays of flattened incoming integers in triple, home and lane order. Each pilot fixes the opening from first deliveries. The [plan](SURVEY_PLAN.md) specifies the preparations, scope and order of follow-up tests. Equality is exact on integer records. No precision for a physical instrument or population error rate has been inferred.

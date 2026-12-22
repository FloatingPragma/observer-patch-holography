# Local work support on two separated singletons

The material and switch records on the two stations have separately certified support. Their accounted work is exactly additive on the specified finite comparison. The same archived preparation gives a nonzero connected response when both inputs use the shared receiver. This establishes the locality premise for the measured ledger terms and isolates the remaining condition on complete rest work. [Protocol](DESIGN.md) · [Original detector counts](records.json.gz)

## Which observers and records

The original marked port is port 1 in level-13 owners 185 and 1642. The authenticated archive reports one mark per owner. Both use contact 0–1 with the actual archived clear neighbor. The second comparison independently repeats the first material and clear preparations at the second station. The two archived polarization rays have squared overlap 0.99482. The repeated-preparation comparison supplies the matched input; the two original archive sources remain separate cohorts. The direct My Passport replay verified the original formation excerpts and owner protocol. [Archive and singleton preparations](../singleton_removal/README.md) · [Owner incidence protocol](formation-protocol.json)

The shortest owner path has **77 reciprocal gateway hops**. Growing either initial owner by 16 graph layers reaches 409 owners. There is no intersection or common touching edge between these two regions. Because a native local layer can move support by at most one owner link, on this carrier a term supported at one owner or an adjacent pair can depend on at most one load through that horizon. In fact the owner-distance bound gives that conclusion through 37 layers. The executed ledger uses one internal booking per station and two independently run switch controllers. This bound requires a fixed local schedule, individually retained public signs, and no remote decision before the local readings. [Two-end finite dependence theorem](../../row_21/material_front/MaterialCone.lean) · [Dependency cone and trace scope](../../row_21/material_front/README.md#the-causal-upper-bound-and-its-assumptions)

For all four load arms, calibrated local readers record both endpoint sectors, both rung labels and their booking sign. Separate stopped copies measure the same material dials before the contact. The same-frame turn and retained SWAP signs preserve the sum of the two calibrated endpoint dials on the full 36-label code. The detector verifies the finite commutator and checks the complete energy distribution independently before and after. Pooling all signs preserves the original denominator. The sign switch borrows and recovers one rung on each minus; its records and clock calibration are separate. [Acquisition](measure.py) · [Count reconstruction](test_local_rest_work_records.py)

## What the measured terms establish

The largest before/after difference on an independently sampled local material dial sum is **0.000911** radians per comparison period. The connected contrast of the summed terminal dials is consistent with zero in every panel. Across both source preparations and both seeded repetitions, its envelope is **[−0.04489, 0.04588]** radians per comparison period after including the separate clock calibration. The counted and clock intervals have at least 98% joint coverage under the detector model. The complete local probability laws give exactly zero for the connected contrast. Changing the other station’s load leaves the local marginal identical in the finite detector law.

In the earlier shared-receiver arm, the same source and its reproduced copy reach one common receiver. Reading only that port, the probability that it is clear and excited has a connected contrast in **[−0.02912, −0.01324]** across both stations, at simultaneous 99% counting coverage. This is a native detector response with joint support. It shows what the separated comparison would have to exclude from the whole work ledger. [Joint-support control and original counts](../rest_work_boundary/README.md)

## What would make this the complete rest-work result

Let the complete four-load work be the sum of the recorded local terms and a residual $R$. The finite theorem gives

$$
D(W_{mathrm{complete}})=D(R), qquad
D(W)=W_{11}-W_{10}-W_{01}+W_{00}.
$$

Every independently supported local term contributes zero to $D$. This includes arbitrary **local** energy references for marked and clear sectors. If the complete residual is zero or has the same separate support, exact additivity follows. If its absolute magnitude is bounded by $\epsilon$ on each load, the complete connected work is bounded by $4\epsilon$. Equal physical single increments and a 511 keV anchor then give exactly 1,022 keV for the pair in the zero-residual case. [Finite ledger and anchored conclusion](LocalRestWork.lean)

The tested seam clocks fix level gaps within each sector. With both sector floors set to zero, the measured single-load dial increment is approximately **−0.54414 radians per comparison period**. A local sector reference can change that increment and cancels from its connected contrast. A common pair-only energy term would require support reaching both sources and cannot enter any tested local summand. Its presence in the **unmeasured** rest-work residual is still compatible with the records. Applying a nonzero count-dependent phase changes the largest measured probability by less than $1.1\times 10^{-17}$ in the replay, consistent with exact invariance on each fixed inventory. Additional runs of the same detector therefore tighten the local counts without bounding that residual. [Finite inventory obstruction and reversible receiver controls](../rest_work_boundary/README.md)

A complete independently calibrated local energy measurement, or a theorem attaching the entire physical source and apparatus work to the recorded local terms, would settle this last condition on the same preparation. The finite Maxwell face ledger is complete for its measured field and current variables. The required map from these singleton and apparatus records to those variables still needs a demonstration. OW-02 remains Partial. [Existing finite field-energy theorem](../../../../../../Lean/Screen/LocalEnergyBalance.lean)

## Replay

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.local_rest_work.measure
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_02/local_rest_work
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_02/local_rest_work/LocalRestWork.lean)
~~~

Add the following option to the measurement command to authenticate the original source excerpts and carrier protocol directly.

~~~sh
--archive '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'
~~~

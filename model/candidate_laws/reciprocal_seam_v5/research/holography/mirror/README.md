# What observer 0 can recover about two neighbouring arms

[Holography](../README.md) · [Plan](PLAN.md) · [Contact identification](PHASE.md) · [Lean](Contact.lean) · [Rank proof](audit/README.md) · [Wave response](propagation/README.md) · [Entropy](entropy/README.md) · [Expansion test](scale/README.md)

**2a · Measured field.** On a registered v5 guide, a single binary detector at observer 0 (C) can reconstruct the full joint statistics of two specified arms. Its first 24 return probabilities and normalization suffice exactly on a 25-dimensional real comparison space. An inverse calibrated from counts alone predicts the outcome of both independent arm probes and much later detections at C. A second comparison identifies a nonzero [two-occupation phase](PHASE.md). This is a finite interacting neutral occupation field with a specified preparation and detector. The same records permit independent probes of its entropy and temporal correlations.

**2b · Relation to a volume.** Two of the sites are $A_1,A_2$ in the [shared order](../diamonds/README.md). These names match the registration, and the two arms can be distinguished by the detector. The two signs below label opposite apparatus arms. Interpreting them as opposite signed depths in a common astronomical frame would require independent ranging and orientation. No spectator clock, absolute energy, gravitational response or dimension of the material motion is inferred from the rank.

## Which records enter?

Use [these contacts](sites.json) of v5 job `20261216-v5-r13952-02`, shot 0. Level 202 manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. In order along the guide,

| Site | Key | Role |
|---|---:|---|
| $F_-$ | 1597151115 | Far minus |
| $N_-=A_2$ | 1597151113 | Near minus |
| C | 1597151118 | Observer 0, vacant at the cut |
| $N_+=A_1$ | 1597151119 | Near plus |
| $F_+$ | 1597151117 | Far plus |

The two preparation auxiliaries $S_-,S_+$ are 1597151112 and 1597151114. An additional minus tap H is 1597150790. The [registration check](registration.py) verifies priorities 3, 6, 19, 20 along the path and 4, 43, 7 for the additional $F_-S_-, F_+S_+, N_-H$ contacts respectively. The same order pattern occurs at 15, 54, 231 and 1,016 centres on complete Levels 1–4. These are opportunities to run the protocol. Only the sites and orders were taken from these archives. The detector counts below are **new simulations on fresh copies**, with the exterior held fixed. A count is one terminal measurement per copy. One complete guide return has four consecutive contacts from minus to plus and two continuing contacts for C. A return and a home-journal version are different clock marks.

Use vacancy 0 and one neutral label 4, zero link flux, at most one initial single on each arm, and the [v5 release](../../../SPEC.md#release-and-detection). A launch starting at $N,F,S$ is followed by the stated number of unmonitored alternating $NF,FS$ contacts, starting at $NF$. A primary P or R launch starts at $N$ or $S$ and first offers both public comparisons $NF,FS$, keeping their tapes. V has no launch. Each numbered suffix counts the unmonitored contacts *after* any primary. At the cut park $S$. Tracing its outcomes and retaining the effect of prior records leaves the comparison blocks $\mathbb C\oplus M_2$ on each arm, with the two-dimensional block testing the coherence of $N$ and $F$. The calibration is one of the following five-element lists on each side.

| Experiment | Calibration per arm | One-arm preparation determinant | Frozen forecast | Held outcomes |
|---|---|---:|---|---|
| Mixed settings | vac, N0, F0, N1, N2 | $-1/2$ | [Seal](freeze.json) | [Counts](held.json) |
| Primary on both arms | V, P0, R0, P1, P2 | $-1/128$ | [Seal](primary_freeze.json) | [Counts](primary_held.json) |

**Sensing C.** In the calibration and on 33 further pairs in each experiment, measure the terminal occupancy of C on independent copies stopped after each of returns 1 through 48. There are no earlier position measurements on a copy. The count-only [decoder](decoder.py) receives calibration matrices and the 33 C rows with the same stop labels. It sees neither the intervening placements nor the launch recipe for a row.

**Checking C.** Independently at the cut, on each side measure five effects. These are the unit, near occupation, far occupation, near occupation after one $NF$ contact, and near occupation after a further tap protocol from the same cut. For that last effect use $NF,NH,NF$ on minus and $NC,NF$ on plus, with fresh vacant H and C. The sides use disjoint contacts on this copy. The 25 joint effects include eight single and sixteen double readings plus normalization. Each local matrix has determinant $-1/8$ in the [probe basis](instrument.py) of vacuum, near, far and the two equal-power superpositions with relative phases $0,\pi/2$. Also withhold C's terminal detections after 53, 79, 127 and 193 complete returns. No tap acts on a copy used for a late detection.

## Why the recovery is exact in the stated space

The real dimension of the two-arm effects is $(1+2^2)^2=25$. Both sets of 25 product calibration preparations span by the determinants above. For a calibration matrix $D$ of C readings (including the unit), the [integer audit](audit/README.md) proves that the unit and first 24 returns have rank 25. Any shorter list of binary probabilities gives insufficient dimension for arbitrary normalized inputs in the blocks. Let $DR=I$ and let $B$ be the calibration readings of any second instrument on the same inputs, linear in the preparation. If a target input has coordinates $c$, its C record is $u=cD$ and the prediction is
$$
                         uRB=cDRB=cB.
$$
The direct arm effects also span, so in the ideal experiment the transfer works in both directions. This is equality of expectations, including all joint arm effects on the specified blocks. The proof uses the same calibrated comparison principle as [`Panel.only_reading`](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean#L164). [`predict`](Contact.lean) checks the matrix identity. Signed weights are allowed. Reconstruction requires repeated copies. It supplies neither a single-trial history nor a quantum operation that recovers an arbitrary qubit from a classical bit.

**Control on scope.** Allow inter-arm coherence at fixed total number. The usual C history then has rank 30 of 33 for all times combined. [Two orthogonal initial modes](audit/README.md#result) give identical C readings. One extra exchange on the minus arm before respectively one, two and three usual returns restores rank 33. These three additional binary settings are minimal in that class. In a separate sign test, two isolated exchanges on either arm reverse its near-minus-far sign while leaving the other sign unchanged in [all eight sharp settings](result.json). This is an operation on the two sites of that arm.

## Finite counts and controls

Each terminal proportion uses a binomial draw of size $2^{36}$ from the registered prediction. The 8,936 entries across the two panels and phase controls, including deterministic unit entries, fit a preassigned ceiling of 20,000. With $\epsilon=0.000012$, the simultaneous sampling risk is at most $2\cdot20000\exp(-2\cdot2^{36}\epsilon^2)<0.000102$ under independent trials within a setting. No assumption of independence between different proportions is required for that union bound. The plan followed a pilot on this guide. This is a test of a detector inverse on the simulated law. The shots supply no experimental evidence from a human laboratory.

| [Audit](check.py) | Nonconstant tests passed | Joint arm tests among them | Largest absolute error | Largest error as fraction of its own allowance | Swapping matched sides failed |
|---|---:|---:|---:|---:|---:|
| [Mixed](result.json) | 924/924 | 528 | 0.00001994 | 0.0432 | 164/198 |
| [Primary](primary_result.json) | 924/924 | 528 | 0.00006721 | 0.0347 | 178/198 |

The 924 comparisons in each row include 792 arm and 132 late C readings. The swap control uses only the four matched tap recipes including the unit. Recording every intermediate placement instead of leaving the release unmonitored misses 2,709 of 2,784 early C proportions in the first experiment. [Independent replay](verify.py) also compares the exact dyadic recurrence with the registered sector evolution and primary branches.

**Error proof.** Hats denote measured proportions. Freeze the approximate right inverse $R$ of $\widehat D$ and output weights $W$ rounded on a $2^{-27}$ grid. Use the maximum absolute row sum norm. Write $\delta=\|I-\widehat D R\|_\infty$, $\eta=\epsilon\sum_{ij}|R_{ij}|$. Since $u=cD$, expanding $c=\widehat uR+(u-\widehat u)R+c(I-DR)$ gives
$$
 \|c\|_1\le K=\frac{\|\widehat u R\|_1+\eta}{1-\delta-\eta}.
$$
Both denominators are positive. Expanding $\widehat uW-\widehat b$ about $u=cD$, $b=cB$ and then the measured calibration matrices gives the following bound for column $j$.
$$
 K\max_i|\widehat B_{ij}-(\widehat D W)_{ij}|
   +(1+K)\epsilon(1+\|W_{\cdot j}\|_1).
$$
The audit multiplies stored integers and checks each bound rounded outward to a billionth, with no new fit. The separate [phase result](PHASE.md), [entropy comparison](entropy/README.md) and [two-mark test](scale/README.md) state their respective assumptions and additional sampling families.

## Replay without overwriting the sealed runs

From RER, with assertions enabled and `python-flint`, NumPy, SciPy and SymPy installed, use the tests below. The optional variable `OPH_V5_OBSERVATIONS` adds the full small-sphere registration check. `OPH_TRACK_RECORDS` may point at the workspace's `output/v5-world-20261217/tracks` directory to include the retrospective cross-guide transfer. The saved count and prediction files suffice for the other tests.

~~~sh
d=model/candidate_laws/reciprocal_seam_v5/research/holography/mirror
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Contact.lean")
~~~

The [first draw](draw.py) used stages `train`, a call to `decoder.py` as a module, `freeze` and `held`. The [primary draw](phase.py) used `train`, `seal` and `held`. These generators are for an empty output directory in a separate package copy. Verify the originals in place with the tests.

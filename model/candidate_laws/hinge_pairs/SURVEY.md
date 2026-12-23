# Can one receiver identify two simultaneous changes?

[Plan](SURVEY_PLAN.md) · [Trial](survey_trial.py) · [Decoder](survey_reader.py) · [Checks](test_survey.py) · [Pairs](survey.json) · [Corners](../hinge_corners/survey.json)

**Yes, on these two Level 1 bookings.** Each of twenty receivers identifies both switched rings from its own deliveries 5 through 12. The two panels meet the [finite reconstruction theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L984-L1004) for a specified comparison of the switches. Their three-dimensional map places six different pairs at the same mean position. All six give distinct readings. Hinge Pairs and Hinge Corners both pass. The final law remains open.

## 1 · What is changed?

Run the [registered openings](SURVEY_PLAN.md) on each law separately. Infer contacts from [late corner differences](TURN.md) and enumerate their [rings](RINGS.md). Panel P comprises the 60 homes on the twelve disjoint five-sided rings. Panel Q comprises the remaining 20. The receipts list anonymous addresses in both panels. Each P home has one lane from Q. No points or original addresses enter the decoder.

A switch reverses both opening signs on every side crossing out of one ring. Each individual change of frame at a home touches a corner vote twice. Thus the repair visits the same defects and leaves the same counts. Write $S$ for the diagonal sign change on all slots of the selected homes. The local mean reflection and internal turns commute with $S$. External transport takes its two endpoint signs. Hence the full delivery operator changes from $U$ to $SUS$ and the launch $x$ stays fixed. At an outside receiver the change after $t$ deliveries is the corresponding part of

$$
U^t(S-I)x.
$$

For two disjoint groups the two changes add **at every outside receiver**. At a switched home the left factor $S$ acts too. This proof assumes fixed deterministic preparation, identical priority and the stated linear response. It predicts readings on another execution. All pair shots run from the opening through actual settlement and delivery. A pair trace never comes from adding calibration files.

## 2a · What can the panels read?

Each P home compares its first incoming sign from Q to a blank. Count changes by sender. The twelve sharp rows of these twenty counters appear as lists of nonzero columns in each receipt. The blank, twelve single switches and 66 sums have minimum Hamming distance five. Thus two arbitrary counter errors or four known erasures are correctable. Three errors toward a single switch can turn the blank into a false identification. This is a classical code for the specified settings. On each pair shot we corrupt two counters before decoding. The tests also exercise every two-counter support on all 79 words.

For Q, subtract the measured blank at each of its 72 local entries per home. Use arrivals 5 to 12 with nine incoming words each. Calibrate on singles only. Recover both switches from P, then predict the whole Q displacement before comparing with the pair readings. Adding the blank restores raw units. An independent inversion at **each** Q home gives the same answer using just that home's calibration and held readings.

| Law | Opening | Correct Q words | Different from blank | Errors swapping two Q labels | Errors applying addition inside P |
|---|---:|---:|---:|---:|---:|
| Pairs | 14130300 | 95,040 | 89,370 | 27,780 | 38,569 |
| Pairs | 14130301 | 95,040 | 89,520 | 26,260 | 38,708 |
| Corners | 14130300 | 95,040 | 87,154 | 27,260 | 35,966 |
| Corners | 14130301 | 95,040 | 87,769 | 25,500 | 36,790 |

The lengths count integer comparisons within deterministic runs. They give no estimate of independent sample size. Every delivery is checked against the second implementation of its law. The trace SHA-256 takes the concatenated binary digests of the pilot, blank, singles and shuffled pairs in that order. Reuse the indicated seed for scrambling and add 6000 for the pair permutation.

## 2b · A common survey

For either panel let $D$ have a row for the blank and each single switch. Append a counter equal to one. The blank has zero displacement. Each displacement table has row rank twelve, even for one Q home. Choose twelve independent columns modulo 241, which certifies independence over the rationals. With the counter this gives a nonsingular minor of order thirteen. Selecting those columns and multiplying by its exact inverse gives $B$ with $DB=I$.

Use half the pair displacement and the unit counter for $Y$. The two nonzero weights in $YB$ are each $1/2$. These are relative switch counts in the chosen preparation. We solve with integers before division, require nonnegative weights and verify $YBD=Y$ on every column. Predicting Q from P verifies $Y_P B_P D_Q=Y_Q$. One completed preparation gives one mark at each panel. Differences of successive means are changes per preparation in the imposed ordering. This supplies positive tick units for the table. It establishes no proper duration or motion of an object.

### Where three directions enter

Choose the strongest contrast of the centered P counts. This comparison is supplied. Keeping every contrast gives rank eleven among the twelve active rows. The measured uncentered overlap is $5I+2A$ with $A$ binary, symmetric and of degree five. Each row has a unique other row with no direct or two-step link. Write $J$ for this exchange and $H$ for the all-ones matrix. The reader checks

$$
J^2=I,\qquad A^2(I-J)=5(I-J),\qquad (A+I)(I+J)=H.
$$

$A$ commutes with $J$. Away from constants the even sector has eigenvalue $-1$. The odd sector splits equally between $\pm\sqrt5$ by its zero trace. The strongest centered response therefore has multiplicity three. Scaling its projector to unit diagonal gives

$$
G=(I-J)+cA(I-J),\qquad c=1/\sqrt5.
$$

Add a zero row and column for the blank $O$. Then $G^2=4G$ and $\operatorname{tr}G=12$. Take three active rows $i,j,k$ with mutual products $-c$. The differences $O-i,j-i,k-i$ give exactly the [anchor block](../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean#L279). The tests reconstruct the projector independently by interpolation on the full count spectrum. For the difference matrix $L$ they verify positive leading minors of $M=LGL^T$ and $GL^TM^{-1}LG=G$. These are the span and positivity premises for this table.

This recovers the same symmetry used to [draw the screen](../hinge/screen.py). The blank is an address for a preparation. It supplies no central observer. Each of six opposite pairs has zero mean. Across their fifteen pairwise comparisons at least 1,439 of 1,440 Q words differ on Pairs and at least 1,430 on Corners. Predicting a reading needs additional information beyond the mean. Establish independent ranging, clocks and a response to a source before interpreting this chart as a physical volume with gravity.

```sh
python -B -m model.candidate_laws.hinge_pairs.survey_trial
python -B -m model.candidate_laws.hinge_pairs.survey_trial --control
```

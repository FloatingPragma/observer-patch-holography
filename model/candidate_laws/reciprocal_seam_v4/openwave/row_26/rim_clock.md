# Which two rim records go with C's reading?

**The order of contacts allows nine choices at C. They give four different pairs of entropy slopes.** A symmetry relates each choice to one with the arms reversed at C's next encounter. It does not identify which rim clocks measure the boundary of a physical ball.

[Word probabilities](rim_clock.json) · [Calculation](rim_clock.py) · [Full sequential replay](test_rim_clock.py) · [Action at a single choice](rim_sampling.md) · [Position test](occupancy_entropy.md) · [Independent return](../row_27/guide_echo.md)

## 2a · Appointments on three clocks

Take the [seven holders](seven_flow.md) from release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated measurements on fresh copies of the [one-mark preparation](cap_budget.md) with fixed exterior at G. The counts include every wait after matched release. No global simultaneity is needed.

At C9 the last B contact has just finished. B can measure before BF, after BF, or after AB. Its three appointments are B9, B10, B11. D's most recent contact with C was at D6. D can measure there, after DE at D7, or after DG at D8. When C waits until C10 it has just met D, so the D appointments become D10, D11, D12. The B appointments are unchanged. At each appointment measure one sign in the same basis as in the [reference budget](cap_budget.md).

Each triple consists of mutually accessible reports that can later be compared. No signal can pass between the chosen terminal measurements through an intervening active exchange. For example D6 precedes C9 in count, but D will meet C again only at ten. Each measurement may disturb its own later turns. The [test](test_rim_clock.py) performs the projections at their named writes on all 128 colour words, continues all scheduled interactions through the last measurement and retains all outcomes. This agrees with commuting independent turns and measuring on a common circuit cut.

## Different answers at fixed C9

For the half-quiet reference, each unanimous sign word has probability 10/56. Each other word has probability 6/56. The entropy derivative is −ln(5/3) times the change in the probability of unanimity. In units h=ln(5/3)/7, the pairs below give slopes for the steady perturbations [X/7 and Y/7](guide_balance.md).

| B clock | D6 | D7 | D8 |
|---|---|---|---|
| B9 | (1,0) | (1,1) | (1,0) |
| B10 | (¾,¾) | (½,1) | (1,1) |
| B11 | (1,0) | (¾,¾) | (1,0) |

At C10 transpose this table, starting at B9 and D10. Intervening waits change the recorded counts. They leave the local letter untouched. The original B5,C5,D5 experiment repeats at B9,C9,D9, equivalent to B9,C9,D8. All counts six repeat at ten. The resulting pair of slopes (1,0) followed by (1,1) therefore compares different choices within the two intervals.

## Why swapping the arms works

Let P exchange A↔G, B↔D and E↔F while fixing C. Let W apply CD, BF, AB in that order. The registered sweep F from five to nine is **(PW)²**. The first three gates can be followed by BC, DE, DG because BC commutes with DE and DG. All exchanges have the same angle. This regrouping preserves the local order of every active contact. It does not replace the observed durations of the waits.

The seven columns Fʲ|C⟩, j=0,…,6, have determinant 1/16384. Hence the unitary F has simple spectrum. PW commutes with F and so preserves every steady one-mark mixture. For the first matched cut read B5,C5,D5. For the second read B7,C6,D6. Advancing AB ahead of DE realizes W on this cut. The full word distributions agree after reflection. Moving the independent leaf contacts on either side of the two cuts gives the transposed table. The test verifies the equality of the full operators on a basis of the steady algebra at all nine pairs. A localized launch at C violates the symmetry.

## 2b · Implication for fixed-volume stationarity

Assume each cut is assigned an independently surveyed region and the chosen entropy enters the [fixed-area comparison](cap_stationarity.md) δS=βD, with one nonzero calibration per cut for both perturbations. Then the predicted D_Y/D_X is **0, 1 or 2**. A matched mirror choice keeps the ratio fixed across the two central encounters. A change of the rim appointment alone can change the ratio at one encounter. This identifies a timing ambiguity in the proposed test. It neither invalidates clock comparisons nor measures a change of proper volume. For the Gibbs preparation, [two other changes of the launch](mode_regions.md) test whether timing alone can explain the requested spatial response.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.rim_clock"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_rim_clock"
~~~

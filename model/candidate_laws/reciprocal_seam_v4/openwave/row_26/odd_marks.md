# What happens when another observer adds detail to an odd exchange?

**On the two one-marker preparations, every genuine refinement of an odd report preserves the sign of its change.** There are six separately selected measurements. A single common calibration preparation and six targeted ones suffice to check the result. This gives an alternative to a locality assumption if the radial survey can be recorded jointly with the measured events. It does not supply a radial coordinate.

[Recorded comparisons](odd_marks.json) · [Calculation](odd_marks.py) · [Native check](test_odd_marks.py) · [Two dark probes](end_dark.md) · [Failure on a larger preparation space](pair_marks.md)

## 2a · The seven calibrations

Use the same Level 4 release 291–290–481–483–480 and the fixed exterior in [the marker experiment](end_dark.md). Number positions 0 through 4. In a word |j⟩ only holder j has colour 2, the other four have colour 1. Mix or combine these words coherently as specified there. A and B are counted separately. Use A as origin and reflect the experiment at B. No detector interrogates the marker before the selected terminal experiment. Compare fresh launches, retaining all outcomes and all supplied settings.

Choose one of the six distinct requests in the [eight-slot table](contact_tensor.md) independently of the launch. For each, ask whether a terminal pair is odd under exchange, with an isolated turn on another pair first where indicated. The [sign basis](first_replies.py) resolves all nine answers. This is a supplied terminal analyser. The table also follows from ordinary colour comparisons below.

| Pair tested | Earlier turn | W+ odd | W− odd | Difference |
|---|---|---:|---:|---:|
| 01 | none | .20 | .20 | 0 |
| 12 | 01 | .25 | .15 | .10 |
| 23 | none | .30 | .10 | .20 |
| 12 | 23 | .25 | .15 | .10 |
| 34 | 23 | .20 | .20 | 0 |
| 34 | none | .20 | .20 | 0 |

At a given setting let V be the indicated earlier operation or identity. The only direction in this preparation space giving an odd answer with certainty is b=V†(|i⟩−|j⟩)/√2. On the bright launch b the measured probability is 1. On the uniform mixture of the five marker positions it is 1/5 for every setting. The simulation checks all six bright launches and the common mixture, including every mismatched bright setting.

Now allow another observer to add an arbitrary mark to the **same** event. The mark can be coarse, include misses, or involve other holders. Use a fixed instrument, with no access to a hidden preparation label. The sum A of the positive response operators of all odd subevents is bounded by identity. The two calibrations give ⟨b|A|b⟩=1 and tr A=1. Positivity forces A=|b⟩⟨b|. Every part B satisfies 0≤B≤A, so B=w A for a constant 0≤w≤1. Its change is exactly w times the corresponding entry of the last column. This argument applies even to marks given by a later decision, provided both calibrations hold for the complete procedure. To use this as positivity relative to 11111 in the dark-probe argument, check that the complete marked procedure also gives zero odd hits on 11111. The seven calibrations cover only marker inputs. All native sign tests pass the additional check because every turn fixes 11111 and all pairs are even. The [phase control](end_dark.md) is an example of a later reading that would require its own check.

A useful tolerance check uses ℓ=5 Pr(odd on uniform)−Pr(odd on bright), the trace on b's complement. For any part B and w=⟨b|B|b⟩, the absolute error on the predicted change is at most

    (2/5)(ℓ + 2√(wℓ)).

Indeed the complementary block of B has trace at most ℓ, and by the two-dimensional principal minors its cross column has squared norm at most wℓ. The operator norm of W+−W− is at most 2/5. Use an upper bound on ℓ including calibration errors. Positivity of small signals cannot be concluded from finite precision alone.

## A test using local reports alone

After the earlier operation, ask a spectator distinct from the tested pair whether it holds colour 2 in the launch frame. Independently choose one of the four common bases for the pair. Let C be the event that the initial colour of the first holder changes after the contact and let M be either spectator answer. The [four-basis effect](contact_words.md) of C is (I+P)/4, where P is the odd projector. The spectator commutes with this terminal comparison. Hence

    Pr(odd and M) = 4 Pr(C and M) − Pr(M).

Keep both answers at each detector. At 291–290, 481 reports colour 2 with rates .18 and .22 on W+ and W−. Its raw coincidences with C are .045 and .055. The raw change is negative. The odd coincidences are both exactly zero. The [native replay](test_odd_marks.py) includes the simultaneous contact on the other pair, with the flag recorded first. A mark correlated with the basis choice would require another calculation.

## 2b · Implication for the radial response

In the [local stress identity](stress_balance.md) E=d+x+y, S=x+y−d and F=±(x−y). Each of d,x,y is one of the odd probabilities or a nonnegative multiple of one, including the ends. Thus E, E−S and E+S±2F are positive sums of odd readings. Suppose the radial reports for these quantities subdivide these same events with nonnegative gains, calibrated on a common slice. Keep the complete tally for each original setting and use the same conversion on both arms. **The sign of the change then follows on every surveyed cell**, even with no proposed rule distributing those readings in radius. Signed calibration, loss of the original setting, or an unverified extra source can invalidate this inference.

Use the measured moment differences (2.4,16.8,40.8) for E and both null contractions. Their [positive annular combination](shell_signs.md#from-the-signs-to-the-two-openwave-readings) is zero. With the moment correspondence, the common marked survey and no missing layers, this forces zero changes of density, flux and radial pressure on 1<x<3. The enclosed change there is 9.6. The [clock and release formulas](../row_27/equal_shells.md) would then apply on this source, subject to their physical hypotheses. The [dark-probe argument](end_dark.md) removes the joint-mark requirement on 1<x<2.

The calibrated entropy derivatives in those moments refer to the original instruments at the correlated reference. Adding a mark to the **entropy register** can change the derivative. The trial here checks the stress allocation on separate copies. It does not turn the additional marks into measured areas, or calibrate entropy in units of physical energy.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.odd_marks"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_odd_marks"
~~~

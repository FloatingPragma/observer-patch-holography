# Does removing the measured interaction fix the ordering?

**Two calibrations on the same occupied sites give opposite signs.** The complete transfer, the occupancy statistics and even the joint colour projection agree. What differs is which three colours the calibration sends with the lower stock that reaches 78.

[Full comparison](README.md) · [Exact calculation](interaction.py) · [All twenty assignments](interaction.json) · [Independent checks](test_interaction.py)

This exploratory follow-up uses the same 80-owner release, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Keep the same ordered path, companion at 78, all gaps and both preparation duties. The [earlier nine-site statistic](../common_reference/README.md) uses pair products within a charged cut. Here the calibration requires **two separately neutral inputs**, both using only stocks from the actual transfer.

## What can the observers switch separately?

The nine and 78 cannot be independently switched to blank at fixed outward sums elsewhere. Each arm must be balanced. In the original pickup the lower on the last majority site goes to 78. The other lower goes to the minority site. Keep these two routes fixed. Number the six colour positions from zero in occupied order. Take three to accompany the first route, leaving the complementary three with the second. Each route then has one lower and three colours on N and on P. Each reads zero net charge. Upper stocks can follow their original routes since they carry zero charge.

Read the sharp charge pattern on fresh copies. At those **same sites** use separate stationary calibration copies with the first neutral group present, the second present, both and neither. Unused sites are vacant. This is a supplied four-setting experiment on matched openings. It does not assert that the original body falls apart. The signed gradients and their squared prices use the original meter. Write a and b for the two charge vectors and G for the same grounded inverse. At every subsequent freely counted record the connected work is

    I = W(a+b) − W(a) − W(b) + W(0) = aᵀGb / 9.

It is also twice the inner product of the two measured electric fields divided by 18. Compare all products on each sharp charge placement before averaging. No link shares enter. The independent test computes fields by a pseudoinverse of incidence. Subtract I from each whole price and compare the sums of the two isolated neutral controls. The transfer difference still cancels all constant per-stock offsets. These controls have different identities from the original nine and one.

| Duty | Colours sent with the return | I on N | I on P | N minus P after removal |
| --- | --- | ---: | ---: | ---: |
| Full | 0,1,2 | −.536502 | −.185645 | **+.353848** |
| Full | 3,4,5 | +.017854 | −.176691 | **−.191554** |
| Half | 0,1,2 | −.516339 | −.174712 | +.333966 |
| Half | 3,4,5 | +.014786 | −.168360 | −.190806 |

## Can the colour detector choose?

On matched openings project each of the two trios onto its alternating colour singlet. All colour permutations preserve charge. The [source columns](../triple_balance/measure.py) have the same signed 48-word colour vector up to a common sign in all 81 assignments in each class. For a colour cut S, contract that integer vector with the two three-index alternating tensors in occupied order. The probability is the squared contraction divided by 48 × 36.

* For all eight cuts taking one colour from each original pair the calibrated excess is positive at both duties. **Their singlet probability is zero.** Exchanging all three original pairs internally negates the source and exchanges the two factors of the product singlet, leaving the product unchanged.
* The other twelve cuts have contraction ±24 and probability 1/3. At full duty eight give a positive corrected excess and four a negative one. The two displayed choices use exactly the same projector since they only exchange its factors. Projection preserves the distribution of charges because the pass probability is constant across placements. It changes the colour preparation. No subsequent rank coherence is inferred from these opened copies.

Thus the original colour comparison does not tell the observers which neutral control belongs to the companion. The **measured interaction itself** distinguishes the controls when they are performed. Neither choice isolates a rest price of the original charged nine. A comparison must identify the response of the same nine while independently bounding the companion interaction. The complete transfer reading and OW-14 assessment stand.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.separated_clock
python3 -B -m "$m.interaction"
python3 -B -m unittest -v "$m.test_interaction"
~~~

# Which exterior reports pay for an interior entropy gain?

**2a · A repeated interior reading.** On the three [registered guides](../../openwave/row_26/offset_inputs.json) use the [steady complementary preparations](../../openwave/row_26/shared_source.md) and the zero-field visits checked in [the earlier replay](../../openwave/row_26/test_moving_ceiling.py). The [receipt](rim_time.json) names all holders in order and checks release 20261203-electric-seams-v1 against the existing manifest digest. The preparations and projective sign readers are supplied follow-ups. The probabilities below are calculations on the registered turns. They carry no sampling error.

Count each holder's continuing writes from release before B, including waits. Alternate B=(23,45) and A=(12,34,56).

* At one the interior pair 34 records its exchange sign X. At two the exterior pairs 12 and 56 each record a local exchange sign. Their product is Y. At five pair 34 records Z. Keep all trials, including both ways to get each product. Holder 1 can separately record its own final letter at five.
* Use the steady table (I+tU)/20 for −1 ≤ t ≤ 1, where U complements every letter. All unmonitored proper subsets at every visit give the same statistics and ordered exchange 4.8 stays fixed. The two endpoints even have the same spectrum. At two a double interior odd is deterministic conditional on X odd. At counts three and four its joint rate is 1/8 independently of t. Five is the first informative repeat after the two exterior readings under this schedule.
* For signs X,Z each odd rate is .3. Their joint odd rate p=(71+6t)/640 predicts every joint interior frequency. Absolute errors below 3/320 per joint odd rate discriminate the endpoints. The entropy derivative with respect to p is ln[(.3−p)²/(p(.4+p))], negative since p>.09. From t=1 to −1 interior Shannon entropy rises by .00863682 nats.
* The two products are possible for every interior history until t=−1, when only positive Y remains possible after odd X. The smallest nonzero triple probability at the two endpoints is 1120/40960. Exact zeros require the preparation. An arbitrarily small admixture of blank restores every missing answer. Conditional Shannon entropy H(Y|X,Z) falls from .583746 to .444497 nats. Mean log support falls from ln 2 to .7 ln 2. The apparatus offers both products.

**2b · A calibration bound.** The eight-word ceiling has a reference deficit ln 4−H(X,Z)=.174699 nats, larger than the gain. Any continuous estimate of this support term on the whole interval needs uniform error at least .15 ln 2 = .103972 nats. Its limiting and endpoint predictions coincide while the count jumps by .3 ln 2. This applies to a continuous function of independently measured proper area if area varies continuously at matched volume. It leaves open discontinuous assignments and other registers. On the open interval the count slope vanishes despite the interior entropy slope.

**A positive saturation control.** Keep only whether X=Z. On agreement retain both exterior signs and split double odd by holder 1's final letter. On disagreement retain only the number of odd signs. These exterior summaries require a comparison with the interior report. Every raw branch is possible for |t|<1. The repeat probability r=(199+6t)/320 is 5/8 at t=1/6. Exactly there, binary entropy plus r ln 5 + (1−r) ln 3 reaches ln 8. The opposite derivatives have magnitude (3/160) ln(5/3) = .00957798 nats. No smaller register can saturate for that binary interior in the open interval because no fraction with smaller denominator lies between 193/320 and 205/320. The individual joint words have unequal measured frequencies. Saturation here concerns the interior marginal relative to the completion counts.

Retaining both signs in every case instead gives four completions for either report on the same raw trials. The reporting rule selects the slope. An independent proper-volume match and tangential survey have to select the physical exterior and test its change, including the normalization. Neither exchange nor the supplied report provides that measurement. See [the area threshold](LapMap.lean) and [the calibration bound](RimTime.lean).

From RER run

```sh
k=model/candidate_laws/reciprocal_seam_v4
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.rim_time
.venv/bin/python -B -m pytest --import-mode=importlib -q -p no:cacheprovider "$k/research/carrier_motion/test_rim_time.py" "$k/openwave/row_26/test_moving_ceiling.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/research/carrier_motion/RimTime.lean")
```

The [independent replay](test_rim_time.py) propagates complementary word pairs by integer permutations with all divisors deferred. Through five visits there are twelve turns and four sign projectors. Clearing 2¹⁶ gives amplitudes bounded by 2¹⁶√2. The integer products and sums fit exactly in binary64.

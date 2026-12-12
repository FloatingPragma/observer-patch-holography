# Can both neighbours hear the same flash?

Before the replay, select the lexicographically first oriented ordinary six-sided face in the registered surrounding chart whose owners exclude X,Y,B,C and whose signed sides are unchanged on full surrounding enrollment. Hold that loop fixed for all seven active masks in both surroundings. On fresh copies send a unit pulse and its negative. Each of X and Y reads the signed change from the blank on its incident electric seams. Compare the two responses on the same seam at opposite launch signs. Require magnitude above 0.00001 on at least one seam at each receiver in the first 64 comparisons, with observations rounded to one part in a billion. Neither observer sees the other’s answer before deciding.

A bridge cannot receive an electric change from a circulating field. We predict that the common signal selects exactly the masks with two or three enrolled central contacts. Check the prediction with one waiting interval, no choice of launch after seeing returns and no frequency fit. Test a second independent launch on the next eligible face. Check whether asking only Y selects the same sample. Apply the comparison after a strict first birth, keeping both failures separately. No interpretation of a comparison count as a proper clock is assumed.

## Result

**Both fixed launches pick exactly the same four enrollments at each centre, in both surrounding layouts.** This supplies the selection premise of [Listening.lean](Listening.lean) on these charts. The trigger gives an operational reason to use one work reading instead of two when asking what these particular observers can compare.

[Signed electric readings](listen.json) · [Replay](listen.py) · [Independent checks](test_listen.py) · [All births and the two-work identity](NOTE.md)

At 59 and 58 and at 22 and 28 the weakest positive maximum across the two flashes was 0.069122549 electric units. On each one-link trial X saw zero. Y alone saw the flash in every case. Both signs passed the reversal check. The simulation uses differences with the launch omitted. By linearity of the parked field advance these differences can be propagated directly from the signed pulse. The counts are quantized simulated means. The four exits and their backgrounds were checked in [the all-offer replay](all_offers.py). An electric seam of a bridge has the same face on both sides. Its circulating electric increment vanishes exactly. Neither the orientation of the pulse nor a longer recording removes that cancellation. Nothing here prohibits an electric write by a material exchange on that contact.

At uniform stocks, about 10.405% of offers have no qualifying birth, another 1.657% give a birth without a common flash, and 87.938% have both. Use the exact fractions in the record. The identity of the shared event matters. Asking only Y reverts to the seven active masks of the [previous test](NOTE.md). Keeping all trials with a common signal **without requiring a birth** leaves the free optical response independent of the spare stocks.

## The implication

Call the vacancy rate at B $r$. With $q=31/256$ the four weights before normalization are $(1-q)^2$ times $1-q,q,q,rq$ in the order all present, B missing, C missing, Y missing. C's stock distribution drops out because the only opening in which C could fire first has no common flash. This remains true for correlated spare stocks independent of the offers. Let $p$ be the fraction with Y missing, $W$ the average work at Y and $K$ the number of missing central contacts in this sample. Then

$$
 p=\frac{rq}{1+q+rq}=\frac{16 W-27}{245},\qquad
 \langle K\rangle=\frac{2q}{1+q}+\frac{1-q}{1+q}p .
$$

At uniform stocks $p=31/2040$ and $\langle K\rangle=31/136$. For each optical filter, use the three single-closure losses $L_Y,L_B,L_C$ predicted from the open contacts. Without any rearrangement of the weights after inspecting the light measurements, predict the loss on retained trials as

$$
 L=p L_Y+(1-p)\frac{q}{1+q}(L_B+L_C).
$$

The work reading predicts all 72 reweighted means within $3\times10^{-9}$ of the stored optical means. These use the same underlying optical trials as the seven-mask comparison. At 59 with registered surroundings and argument 0.7 the uniform measured loss is 0.188902. The two trials previously matched in Y work are now distinguishable by Y work alone. The conditioning changed their means.

On the regular optical calibration, **provided the same selection continues to hold**, the mean loss in ordinary units changes by $(225/287)\Delta p$. Applying [the relative-entropy identity](Relative.lean) on the four masks, with the pre-birth reference restricted to observers hearing the flash, gives the first variation

$$
 dI=\frac{16\log 7}{245}dW=-\frac{287\log 7}{225a}\,dA_{\rm opt}.
$$

The finite implication, conditional on the selection, is independent of the receiver threshold. The threshold itself was tested only on these two small spheres. The coefficient differs from the one for fixed last-link frequency in the unfiltered sample because the probability of a lone spare closure given that Y is present also changes. It is a coefficient for these records. Calling it a universal entropy per proper area would require a separate proof of the geometric calibration. Hearing the same flash establishes a common event. It provides neither an enclosed three-volume nor an exterior clock gradient.

From the research repository root run

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.return_area
python -B -m "$pkg.listen" --verify
dir=model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/rotating_rim/return_area
python -B -m pytest -p no:cacheprovider -W error -q "$dir/test_listen.py"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$dir/Listening.lean")
~~~

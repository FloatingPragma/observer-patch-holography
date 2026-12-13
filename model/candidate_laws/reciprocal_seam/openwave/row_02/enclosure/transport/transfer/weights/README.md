# Can the placement odds weigh the arriving single?

**The odds move in the opposite direction to the stationary field cost.** The discrepancy survives a different positive calibration on every contact and a selection that retains only repairs with zero electric writes. These sharp readings cannot calibrate the single's absolute cost by the proposed thermal rule.

[Sharp weights and contact order](readings.json) · [Reverse calculation](measure.py) · [Independent count and positive control](test_measure.py) · [Transfer apparatus](../README.md)

## Which observations enter?

Use the same Level 202 ring. Observer 1553777120 is position 0 and 1553777122 is position 2. The observers compare a single lower at 0 against one at 2. The other five ring seats are either vacant or occupied by upper singles. Three leaves hold positive colours and the remaining leaves hold uppers. The digits in a setting identify the three positive leaves. Each entry below is the ratio of the probabilities of **two complete sharp words**, position 0 divided by position 2. The transfer itself is a separate booked comparison.

| Material comparison | Seats | 024 | 015 | 123 |
| --- | --- | ---: | ---: | ---: |
| Home | Either | 1 | 1 | 1 |
| After primary repair | Upper | 1 | 3/4 | 4/3 |
| After primary repair | Vacant | 1 | 2/3 | 2 |
| After repair, zero writes | Upper | 1 | 4/5 | 5/4 |
| After repair, zero writes | Vacant | 1 | 1 | 3/2 |

The archive fixes enrollment, order and the exterior partners' incoming loads. The probabilities are calculated for fresh independent home draws on the twelve owners with these contacts held fixed. Retain runs with no strict split across the boundary. Eleven exterior contacts enrolled and one abstained. No later sibling assay enters. The [home rule](../../../../../../coupled/coupled_run.cpp#L121-L125) gives vacancy, single and double probabilities 1/7, 5/7 and 1/7. The [sharp comparison](../../../../../../coupled/electric_run.cpp#L77-L84) with the held half unread gives each code label probability 1/5 on a single. Thus each resolved word has weight $7^{-12}$. Grouping the three colours multiplies all weights by 27. These are probabilities under the declared preparation, with no estimate of frequencies across seeds or the one archived slice.

The replay checks the sharp repair columns against the Collider and works backward over all incoming words, summing squared amplitudes over unread collar outcomes. One final lower allows at most one strict split, with an adjacent upper. Each compatible double–vacancy origin adds half a home weight. With upper seats either orientation works. With vacancies only an upper on the spoke can partner the lower. A double on the ring splits with that spoke only if it meets it before either adjacent vacancy. Spoke 0 precedes both rim contacts (17 before 24 and 27). Spoke 2 follows both (32 after 25 and 31). These ranks give order alone. A double ending as the lower writes zero. The opposite orientation writes three thirds in magnitude.

The stationary gradients in the [electrical comparison](../readings.json) are supplied on the single active face. The primary records establish changes, leaving the absolute preparation unmeasured. The unrestricted repair rows compare the material marginal with a separately prepared gradient for each final word. For the zero-write rows the same stationary gradient can be supplied at home and remains stationary through every repair. The tests do not establish a thermal ensemble on the full surrounding faces.

## A bound for unequal local calibrations

Let $k_f=\log(p_{0,f}/p_{2,f})$ for setting $f$. Test the [Gibbs identification](../../../../../../../../../Lean/Thermodynamics/GibbsReferenceEnergyIdentification.lean) on this sharp marginal with a fixed additive price for every site and label, and fixed nonnegative gains $w_i$ multiplying the electric costs $E_i^2/36$. This allows unequal local clock factors and any fixed nonnegative division of a link's cost between its ends. Each move changes only two material labels. All additive material prices cancel from $k_{015}-k_{123}$ at a given seat type.

The six oriented ring squares change by $(0,4,1,1,1,-1)$ for 015 and $(-4,0,1,-1,-1,-1)$ for 123. Every leaf square is unchanged. The predicted contrast is therefore

$$
 C=(4w_0+4w_1+2w_3+2w_4)/36.
$$

The home contrast is zero. After repair the vacant-seat contrast is $-\log 3$. Hence at least one of those two log prices needs a correction of at least $(C+\log 3)/2$ nats. With zero writes the corresponding bound is $(C+\log(3/2))/2$. A planted thermal control of uniform gain six gives the predicted positive contrast 2 even with an extra site price.

There is a separate check allowing **any** electrical contribution common to the two seat types, even of either sign. The two calculated contrasts differ by $\log(27/16)$ after repair and $\log(25/24)$ with zero writes. A common prediction needs at least one error of a quarter of the corresponding difference across the four log prices. A term coupling the seat and supplier patterns or a different resolved reference needs its own measurement. The result excludes this price rule on the tested marginal. It gives no absolute mass or independent modular clock.

## Replay

Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. From RER, with the mounted archive and adjacent Collider for the first command, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.weights
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_measure"
~~~

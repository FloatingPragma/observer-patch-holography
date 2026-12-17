# One crossing calibrates the count in two nested return intervals

**2a · The measured premise.** At site 7 on entry 1235, compare five monitored visitor reports from the [existing trial](axis_words.md) at writes 57, 60, 63, 66 and 69. The same receiver's separate initial reading gives the probability of one crossing. That number fixes every exposure below. The [independent propagation](cell_count.json) checks both signs of the neutral current. The raw increment equals the raw earlier count. After correcting exposure the increment is three times the earlier count.

**2b · The consequence.** Calibrate one tetrahedron from 7's signed directions. The corrected increment predicts .235114101 cubic material units for a specified union. The independent directions at site 1 confirm it. Another assignment of cells to the same records gives .313485468. This comparison tests the equal-cell premise of [the interval inference](axis_words.md#a-volume-from-two-intervals-on-one-clock). It leaves the identification of proper cells and proper duration open.

[Replay](cell_count.py) · [Results](cell_count.json) · [Tests](test_cell_count.py) · [Lean](CellCount.lean)

## Which observations count?

Use release 20261203-electric-seams-v1, campaign 20261213-v4-r13952-01, Level 202 radius 13952, seed 2026120202, shot 0, entry 1235. The mounted manifest SHA-256 is
\(\mathtt{da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07}\).
The [registration](axis_words.json) supplies all seven names. The receiving sites 7 and 1 are 1370899760 and 1370901816. These are simulated follow-ups on the registered turns.

Call the five positions \(X_0,\ldots,X_4\). Use one three-write period per mark, including waits. Select \(X_0=7\). If either \(X_1\) or \(X_4\) misses 7, record zero for **both** intervals. Keep these failures in the denominator. The start probability is .187418 for the positive current and .200647 for the negative current. Failing to condition on start confounds exposure with preparation.

For the two intervals ending at 4 and starting at 1 or 0, count reporter \(i\) at mark \(k\) if \(X_k=i\), \(k>j+d_{\rm out}\) and \(k+d_{\rm back}\le4\), where \(j\) denotes the interval start. Open emission and closed return give exactly \((4-j-d_{\rm out}-d_{\rm back})_+\) opportunities for each reporter. The delays are the first possible monitored transfers on the same schedule, using the [transition matrix](axis_charge.json) with launch in the row. All three reporters 2, 3 and 4 are one period out. Only 3 can return in one period. The other two need two periods. Both endpoints and each counted visit belong to one monitored trial. The two counts share any common event by identifier. No independence between them is needed.

| Slot | Present in | Conditional probability | Retention probability |
| --- | --- | ---: | ---: |
| 3 reports at 66 | Both | \(2a+b\) | \(a/(2a+b)\) |
| 2 reports at 63 | Longer | \(a\) | 1 |
| 3 reports at 63 | Longer | \(b\) | \(a/b\) |
| 4 reports at 63 | Longer | \(a\) | 1 |

## What calibrates exposure?

Use the [earlier home inference](axis_bulk.json), positive-current preparation, site 3 visitor frequency at the **first** write from site 7. The reading is \(p=.4999962716653\). On this guide every scheduled visitor crossing has that probability conditional on reaching the link. This uses the calibrated common exchange and the monitored-period rule. Put \(r=1-p\).

The outer slots through either neighbour have path probability \(a=r(p^2r)(pr)p=p^4r^3\). The central slot at 63 can continue by 3 or 7. Its probability is \(b=r(pr^2)(r^3p+pr)=p^2r^4(1+r^2)\). The two intermediate home probabilities on the required path agree because each is the product of two stays and one two-period return. Their complements therefore have equal total weight. This gives \(2a+b\) at 66. The [direct replay](axis_checks.py) propagates all 140 components through the five measurements, testing the two opposite preparations at fixed exchange. Both give \(a=.00781244174,\ b=.01953159953\) within \(2\times10^{-12}\) of the formulas using unrounded inputs.

Retain reports according to the table, or average the retention probabilities exactly. This uses measured exposure before any lengths enter. No larger common retained rate than \(a\) is possible by discarding reports. The filtered expectations are \(a,4a\). The filter depends on the chosen pair of intervals and both returns. Applying it to other intervals requires checking the exposure again.

## What does a cell mean?

Use the reporter assignments \(3\mapsto1237,\ 2\mapsto2347,\ 4\mapsto2345\). A string here names the four surveyed vertices of one tetrahedron. Measure only \(u=V(1237)=.078371367\) at 7 before predicting the union. Use the single reference exposure density \(a/u\) per period per cubic material unit. The two half-durations differ by \(h=1/2\) period. Hence the corrected-count difference gives \(3u\). With exact calibration, errors at most \(\epsilon\) on the three added conditional probabilities cost at most \(u(2/a+1/b)\epsilon<308u\epsilon\). For \(p\) and its estimate between .49 and .51 a crossing error \(\delta\) changes either positive rate by a factor at most \(\exp(8\delta/.49)\), by differentiating the logarithm of each monomial. These are sensitivity bounds. The calculation uses expected rates.

The other home measures the individual volumes. In units of the measured basis \(2-1,3-2,5-4\), relative to site 2, the integer points in order are
\[
 (-1,0,0),(0,0,0),(0,1,0),(1,1,0),(1,1,1),(2,1,1),(0,1,-1).
\]
The three independent volumes are each \(u\). Adding 1235 and 2456 completes the five-cell triangulation. As a control, keep 1237 and assign 2357 to 2 and 2567 to 4. Holder 4 lies at the midpoint of 67. This time the three volumes are \(u,u,2u\). Adding 1235 completes the alternative triangulation. The tests separate each pair of interiors by an integer face plane and verify total hull volumes. Thus the report assignment, including each represented cell's size, needs an independent justification. The count alone does not select it.

## Replay from RER

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.cell_count"
.venv/bin/python -B -W error -m pytest --import-mode=importlib -q -p no:cacheprovider "$k/test_cell_count.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/CellCount.lean")
~~~

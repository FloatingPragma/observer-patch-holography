# Recovering the recorded advance routes and their interference

Both simulated stations at USB levels 12 and 13 recover the two separately recorded material-route rates from two partial advance meters. The inferred rates agree with independent sharp measurements. Their interference contribution predicts the held meter at gain 4/5. In one rare charged daughter outcome, treating the partial indication as passive misclassification gives a **negative route probability**. The same route's measured sharp probability is positive. The no-go applies to a passive tag with the independently calibrated response in that outcome. [Design](DESIGN.md) · [Complete counts and interval calculations](records.json.gz) · [Finite reconstruction and exclusion](HistoryReconstruction.lean)

The two stations replay 240 held donor excerpts from the USB archive. They independently herald the charged circular parents, compare both calibrated neutral helicities and book the same three face contacts. The future terminal port starts clear. A two-outcome meter reads whether that port has gained a material mark after the second contact. They keep the parent and neutral refusals, meter indication, three signs, terminal site and charged orbital. Each station calibrates the two response probabilities on known clear and marked inputs. All three target masses remain held out. [Held donor provenance](../held_daughter_order/README.md) · [Advance meter](../advance_meter_order/README.md)

## What the two partial banks determine

In each terminal bin, let $A,B$ be the sharp unadvanced and advanced probabilities and let $C$ be the signed route interference contribution with a deferred reading. The gain-$g$ meter indication sum is $S_g=A+B+\sqrt{1-g^2}C$. Its indication difference is $g(B-A)$. These are finite identities of the supplied square-root instrument. The two gains 3/5 and 12/13 give visibilities 4/5 and 5/13, so subtracting sums recovers $C$. The same data recover $A+B$ and $B-A$. All frequencies are per admitted parent and include neutral refusals. [Finite meter identity](../advance_meter_order/AdvanceMeter.lean) · [Independent replay and intervals](measure.py)

Simultaneous 99% exact binomial marginal limits cover both meter calibration and daughter banks, with interval arithmetic propagating uncertainty. Every inferred sharp bin overlaps its independently measured interval. The predicted and observed intervals overlap for every outcome at the held gain, with maximum predicted width **0.007644 percentage points** per admitted parent. The exact replay reproduces the same full sharp outcome law for the two neutral helicities. For the fixed axial parent, the two-minus then plus word, the far mark and the lower charged daughter, the reconstructed upper-minus-lower interference contrast lies in **[0.03441, 0.03683] percentage points**. This comparison isolates the helicity effect in the interference term of the declared face. [Earlier helicity witness](../neutral_helicity_order/README.md)

## Why a passive tag cannot describe the joint daughter records

Use the upper neutral helicity, circular parent line 0 and the two-minus then plus word. The selected outcome ends with the material mark back at its launch port in charged line 2. If the gain-3/5 meter merely misclassified a pre-existing advanced or unadvanced route with its calibrated response probabilities, then the definite unadvanced rate would equal half the indication sum minus half the gain-corrected indication difference.

| Unadvanced rate for the selected daughter | Simultaneous 99% interval per admitted parent |
| --- | --- |
| Passive-tag inversion | $[-3.526,-3.079]\times 10^{-6}$ |
| Independent sharp-route record | $[5.891,6.000]\times 10^{-6}$ |

The negative inversion excludes nonnegative route weights for that passive report model. With the interference term included, the reconstructed route weights agree with the sharp observations. The tested signed read is an intermediate occupancy change on the supplied face. An independently calibrated species-sensitive current and independently identified charged parents and daughters remain open. [Finite passive inversion](HistoryReconstruction.lean)

Read-only replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.advance_history_reconstruction.measure
~~~

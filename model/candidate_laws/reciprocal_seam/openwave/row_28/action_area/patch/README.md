# Can a single observer group use the same two loops to calibrate area?

[Separate legs and turns](../turn/README.md) put the harmonic mean on loops 15 and 16 above 2.25 with a centred source and a local linear response. Uniform fields through the two shared homes force their triangle shapes and raise the floor to 2.59807 squared light ticks. The hypotheses differ from the bound below.

**Three short transfers are enough to decide this comparison.** At Level 202 the group around 1597150344 uses loops 15 and 16. The phases of the transfers and two remote readings require at least **1.67942** square light ticks per owner under the local Maxwell assumptions below. The widest paired wave filter on those same loops gives at most **1.61991**. The two procedures cannot both give that local proper area. In particular the wave filter samples the neighbourhood, and its value changes with the time window.

[Three transfers and four wave records](filter.json) · [Wave bounds](FILTER.md) · [Longer test](record.json) · [Design](DESIGN.md) · [Lean inequalities](Patch.lean) · [Earlier comparison](../FIVE.md)

## What was compared

Use the measured ports of release `20261203-electric-seams-v1`. The radius-3,000 and radius-7,904 cuts agree on the relevant survey. Each receipt includes both manifest digests and the survey digest. The 378-owner survey is contained in the 3,768-owner one. The signed columns and the corner sets of both loops agree. They share a seam and each has six corners. The participants can report to observer 0 in the same component. The launches and exact mean responses are simulated follow-ups on fresh copies. They were not recorded as spontaneous events in the archive.

For brevity add 1597150000 to the following addresses. Move one colour along a clear path by the [balanced transfer](../../../row_14/transfer_clock/README.md). Restore the intermediate labels. Compare early and late arms one free field step apart. Repeat with the path reversed. The electric phase is the same both ways. The remote electric change on an untouched seam reverses sign. Each row gives one preparation and its reverse.

| Track | Phase each way | Untouched seam | Change forward | Face |
|---|---:|---|---:|---:|
| 395–392–344–347–346 | −1/27 | 346–393 | 4/9 | 15 |
| 372–392–344–1108 | −1/36 | 372–1128 | −1/3 | 16 |
| 345–347–344–1108 | −1/36 | | | |

The [action calibration](../README.md) gives electric cost minus the sum of the two phases, L/54 for L steps. On the first two tracks the signed remote means give magnetic coefficients 6 and 6. Doubling the face weight halves each response. Independent two-step turns at 344 recover 6 again on both faces. On separate copies launch unit electric circulations and read the signed rim sums. [Twenty sums per loop](filter.json) reproduce the first 21 spectral moments. [The wave calculation](FILTER.md) bounds the widest pair using all the measured ports and every allowed exterior.

## Eliminate the unknown action scale

Keep the hypotheses of the [triangle argument](../README.md#what-the-observers-record). T is the proper light distance for one field comparison. Z is the common positive coefficient of a canonical Maxwell layer. Put u = TZ. Use the declared phase units, split step, centred fluxes and diagonal magnetic action. Other contributions to either cost must be nonnegative.

* **Electric.** The three internal stations 392, 344 and 347 have disjoint straight triangles in their local planes. Each tested displacement has zero divergence there. Its side fluxes have first moments at their midpoints, including zero on silent sides. For two outgoing fluxes f the third is minus their sum. Integrating by parts and applying Jensen gives cost at least u fᵀGf, with G the Gram matrix of midpoint differences divided by area. It has determinant 1/4. With Q the sum of ffᵀ over the paths, the cost summed at one station is at least u tr(GQ) ≥ u√det Q. The measured determinants are 1, 3, 1. Hence (2+√3)u ≤ 10/54.
* **Magnetic.** Use one unit on face 15 and minus one on 16, an allowed zero-total flux. The measured coefficients imply cost 12. Suppose the corresponding dual regions have disjoint interiors and proper areas S₁ and S₂ on this same layer. They can divide a shared triangle. Cauchy gives 12 ≥ (T/Z)(1/S₁ + 1/S₂). Put aᵢ = Sᵢ/(2T²), since each six-corner face has two owner equivalents. For their harmonic mean H this is 12uH ≥ 1.

Together these give **H ≥ 54(2+√3)/120 = 1.67942286…**. Even one percent relative errors in each phase magnitude and each remote mean leave a floor above 1.629 after multiplication by 0.99/1.01². This is an error budget on that inference alone. The wave enclosures use exact simulated inputs.

With any two of these three transfers, even if both magnetic coefficients are supplied, the same determinant proof cannot decide the widest comparison. For two paths of lengths L and M the weight factor √(vw)/(vL+wM) is at most 1/(2√(LM)). [The test](test_patch.py) checks every pair against the *lower* end of the wave interval. Minimality is restricted to this list and this proof. The paths were chosen after exploring the longer test.

## How much room is there for variation?

[Two complete windings and eight transfers](read.py) test all ten trivalent stations on the union. Each outer transfer joins consecutive spokes along the perimeter. Both windings restore all labels. The two directions give equal phase −L/108 and visibility above 0.96. The [record](record.json) retains balances, signs and the ten matrices. These positive reweightings use the same trials.

| Weights by length (6, 3, 4) | 54 times electric cost | Determinants with multiplicity | H at least |
|---|---:|---|---:|
| 2, 1, 1 | 50 | 8 twice, 5 eight times | 2.1190858 |
| 5, 2, 3 | 120 | 55 twice, 31 four times, 24 four times | 2.1262264 |

The first was planned in the [design](DESIGN.md), the second chosen afterwards. [Lean](Patch.lean) checks the scalar trace inequality and elimination from the supplied costs. No optimality is assumed. For fixed T and spatially variable Z bounded above and below, the electric argument uses the minimum Z and the magnetic one the maximum. The last floor scales by their ratio min/max. Even a max/min of 1.30 leaves it above 1.61991. Doubling both magnetic coefficients instead would halve the floor and lose this exclusion.

On the earlier faces 0 and 2 the widest pair now gives 1.88130 to 1.88215. It passes the old 1.71593 lower bound. It fails the ten-station comparison **if** the action calibration extends across the two sites. The test on 15 and 16 needs no such extension.

## What remains for Λ

If the proposed area were uniform at 1.6309682414 Planck areas per owner here, the sharper action bound alone would require a comparison duration below 0.87583 Planck times under the common-layer hypotheses. The experiment supplies neither that duration nor the proper area. It rules out one local identification of a finite spectral statistic. It leaves the whole-sphere average, an effective optical scale measured over longer paths, and the [same-observer horizon premise](../../static_cap/README.md) open. A disagreement between these simulated area procedures cannot decide between cosmologies.

From the repository root run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.action_area.patch.read
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.action_area.patch.filter
python3 -B -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_28/action_area/patch
~~~

For a mounted replay append `--mounted` and the release observations directory to each of the first two commands. Compare with `record.json` and `filter.json` respectively.

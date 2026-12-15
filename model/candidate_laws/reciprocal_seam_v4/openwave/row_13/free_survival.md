# How often is a split recorded twice on a free release?

**Fewer than one launch in a hundred gives two split records four counts apart.** Among launches with a first split record, between 28% and 39% give another. Simply leaving that first answer on file raises the second split rate. These are probabilities calculated for all free ages of the calibrated two-line preparations.

[Executable check](test_free_survival.py) · [One unmarked stop](singlet_cuts.md) · [Two separate ensembles](paid_survival.md)

## 2a · Both records on the same launch

Use the [same ten holders and inventory](paid_survival.md#2a--what-the-holders-measure) from 1557806147 through 1557806862, with 1557806145 parked. The Level 202 path comes from radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups with supplied detectors.

Start at any continuing count of free motion on N or P. Record one binary answer, leaving no location, side or colour information. Let four visits pass including waits, with every electric write and the same partners as in free motion. Ask the same question again. The full gap question requires two nonempty colour singlets across the vacancy. The narrower question requires all six positives on one side, with a nonempty weak fragment across the gap. Test the two questions on separate launches. A blank control omits only the first record.

| Detector | Guide | Both yes per launch | Increase over blank at second stop, both first answers retained |
|---|---|---:|---:|
| Full gap | N | .0077 to .0098 | > .0068 |
| Full gap | P | .0069 to .0087 | > .0042 |
| Weak fragment | N | .0064 to .0091 | > .0068 |
| Weak fragment | P | .0054 to .0074 | > .0038 |

The [supplied separated controls](paid_survival.md#2a--controls-that-distinguish-the-extra-record) give both answers yes with certainty on either test ideally. No price measurement enters this comparison.

## 1 · Why every initial age is covered

Let X contain both free lines at the chosen offset, G the selected projector and U the next four visits. Let A and B be the Gram matrices of GX and GUGX. The two recorded alternatives add probabilities at the second stop. The blank adds amplitudes. Thus the change is B plus the Gram matrix of GU(I−G)X minus that of GUX.

For each offset the test reconstructs every effect from the two lines and their equal combinations with relative phase 1 or i. It checks the displayed inequalities on both eigenvalues, including B−.28A > 0 and .39A−B > 0. The first yes probability exceeds .016. Later whole sweeps before the first question change only the phases in X. The bounds include mixtures.

Use the [stationary calibration](free_pair_gap.md#numerical-scope). An input map error of 10⁻⁵ in norm and 10⁻⁸ per calculated frequency cost at most 2.01×10⁻⁵ per compressed effect. Add allowances in linear combinations. The first measurement can disturb later motion. These records leave open what happened between stops and whether a fragment kept its identity. The result concerns the mobile nine on each guide. The scoped quartet has a different inventory.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_free_survival"
~~~

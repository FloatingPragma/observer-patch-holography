# Do native two-station load records supply a thermometer?

We tested the unforced preparation at fixed stations 1 and 3 on the 80-observer sphere across 8,192 independent simulator seeds. Both stations recorded their common enrollment in 7,179 releases. The terminal two-load frequencies exclude a faithful nine-word thermal model based solely on the seam’s squared load contrast and arbitrary individual-site weights. The seven observed words admit a simpler description with no fitted contrast temperature. These conclusions pertain to the sharp regional instrument. [Native records](regional-insertion-records.npz) · [Analysis](native_entropy_reference.py) · [Held-out predictions and uncertainty](native-entropy-reference.json)

For sharp loads $i,j\in\{0,1,2\}$, test $p_{ij}\propto a_i b_j e^{-8\beta(i-j)^2}$. The positive one-site weights can absorb local priors, degeneracies and additive chemical potentials. The log odds ratio of any adjacent two-by-two rectangle must then equal $16\beta$. This follows by cancellation of all four one-site weights. Each rectangular odds interval used the conditional noncentral hypergeometric distribution. Bonferroni adjustment covers all sixteen comparisons of the initial and terminal cuts on enrolled and unenrolled preparations at 99%. The pseudorandom preparations provide the independent sampling units.

| Enrolled terminal records | Partner 0 | Partner 1 | Partner 2 |
|---|---:|---:|---:|
| Owner 0 | 96 | 590 | 0 |
| Owner 1 | 602 | 4,595 | 629 |
| Owner 2 | 0 | 579 | 88 |

The rectangle at loads $(0,0)$ gives $-0.01311\le\beta\le0.03845$. The adjacent rectangle at $(0,1)$ gives $\beta\ge0.14306$. Thus the proposed one-parameter contrast weighting cannot explain the enrolled terminal records across the full nine-word instrument, even after introducing arbitrary one-site weights. Every initial-load rectangle includes zero on the enrolled sample. The unenrolled terminal controls actually contain nine $(0,2)$ and seven $(2,0)$ outcomes. The empty cells of the enrolled census are observed zero counts. This comparison alone establishes no exact impossibility theorem for an unobserved event.

On the seven observed words, fit four independent site weights and a contrast slope using only the first half of seeds. The fitted $\beta$ is 0.002710 and the training sample contains 3,605 enrolled preparations. All seven predicted fractions lie within simultaneous 99% intervals from the other 3,574 preparations. Fixing $\beta=0$ and fitting only the one-site weights also puts all seven predictions inside the same intervals. This experiment therefore supplies no calibrated positive inverse temperature for an absolute physical mass. Exchange, other links, the detailed material aperture and an exterior reference could all contribute to a different regional modular energy. The engineered colour and charged-stock thermometers specify and test their reference independently. [Colour entropy meter](../../particles/ENTROPY_THERMOMETER.md) · [Charged-stock regional comparison](COMPACT_THERMAL_WEIGHT.md)

From the RER root run

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.native_entropy_reference --verify
```

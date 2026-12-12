# Five rings in AGC 114905 test both proposed normalizations

At 9.95 kpc the measured circular speed is **26.94 ± 1.83 km/s**. The paired mask and cold stock prescriptions give **62.84 and 64.70 km/s** when applied to the local force of the measured disk. Each overshoots every ring by more than 5.53 plotted error widths in both published reductions. The stars and gas alone undershoot by 1.72 to 4.10 widths.

[Replay](compare.py) · [Recorded numbers](resolved.json) · [Independent acceleration and bound checks](test_resolved.py) · [Source prices](../PRICES.md)

## Measured and predicted speeds

These are the same five H I rings in [Mancera Piña et al.](https://doi.org/10.1051/0004-6361/202450230), first at the fiducial geometry and then at the authors' alternative geometry. The [figure reader](../../../../../../../code/cosmology/rar_deep_regime/udg_transfer/read_figures.py) checks the archive and both PDF hashes. Figure 7 supplies a direct baryonic curve. Figure 8 encodes the stars-and-gas force in two published forward curves. Using the second inversion changes the tightest one-width upper fraction by less than 0.00007. The [five-ring record](../../../../../../../code/cosmology/rar_deep_regime/udg_transfer/rings.json) and [prior scales](../prices.json) are pinned by SHA-256. No speed, inclination, mass or amplitude is fitted here.

| Figure | kpc | Observed km/s | Ordinary | Mask paired | Full stock cold |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8 | 1.11 | 10.81 ± 1.80 | 7.45 | 20.83 | 21.45 |
| 8 | 3.32 | 18.13 ± 1.83 | 13.67 | 37.27 | 38.37 |
| 8 | 5.53 | 24.82 ± 1.77 | 17.58 | 48.03 | 49.44 |
| 8 | 7.74 | 27.19 ± 2.17 | 20.86 | 56.91 | 58.59 |
| 8 | 9.95 | 26.94 ± 1.83 | 22.57 | 62.84 | 64.70 |
| 7 | 1.13 | 9.95 ± 1.80 | 6.84 | 19.94 | 20.54 |
| 7 | 3.38 | 16.82 ± 1.83 | 12.56 | 35.68 | 36.74 |
| 7 | 5.63 | 22.73 ± 1.77 | 16.15 | 45.96 | 47.33 |
| 7 | 7.88 | 24.67 ± 2.17 | 19.18 | 54.50 | 56.12 |
| 7 | 10.13 | 24.25 ± 1.83 | 20.75 | 60.18 | 61.99 |

The two panels share data. The plotted errors condition on the chosen geometry. The boxes below have no joint confidence interpretation and hold the baryonic model fixed.

## How much of each predicted deficit could remain?

Use the two [conditional spatial scales](../PRICES.md) with variance $14/225$ or $4/225$ and orbital factor $k=1+w$ of $1/2$ or $1$. Recalculate the horizon radius from the Level 202 pixel prescription. In SI units the orbit scales $a=k^2 a_{\rm spatial}$ are $7.56630\times10^{-11}$ and $8.64720\times10^{-11}$ m/s². Neither uses the earlier SPARC fitted scale. The local disk proxy at radius $r$ and baryonic speed $b$ gives

$$
v^2=b^2+b\sqrt{a r},\qquad
f_{\rm equiv}=\frac{2(v^2-b^2)}{3 k c^2}.
$$

The second expression reports the extra squared speed in units of a fractional spatial area deficit. On the [weak spherical branch](../README.md#exact-radial-inversion), a constant deficit $f$ at fixed proper volume gives $m/r=3f/2$ to first order. The proxy applies this conversion locally to a disk. A varying spherical deficit instead gives $m/r=(3f+r f')/2$. These observations do not measure a spherical area, its derivative, or an exterior asymptote.

For each upper speed endpoint $u_i$, a positive deficit obeys
$$
 f_{{\rm equiv},i}\le \frac{2(u_i^2-b_i^2)}{3 k c^2},\qquad
 a\le A_+=\min_i\frac{(u_i^2-b_i^2)^2}{r_i b_i^2}.
$$
Each upper endpoint exceeds its baryonic speed. At fixed $k$ a common fraction of a proposed deficit profile therefore cannot exceed $\sqrt{A_+/a_{\rm proposed}}$. This upper-only bound is sharp. At equality the outermost ring reaches its endpoint and all the other rings are below theirs. At the fiducial outer ring one width permits at most $4.7210\times10^{-9}$ for the mask and $2.3605\times10^{-9}$ for full stock, compared with predicted $5.1027\times10^{-8}$ and $2.7275\times10^{-8}$.

| Figure | Widths | Largest lower scale | Smallest upper scale | Mask fraction at most | Stock fraction at most |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8 | 1 | 9.379 | 6.477 | 9.252% | 8.655% |
| 8 | 2 | 3.931 | 11.657 | 12.413% | 11.611% |
| 7 | 1 | 7.033 | 4.627 | 7.820% | 7.315% |
| 7 | 2 | 2.551 | 9.018 | 10.918% | 10.213% |

Scale columns use $10^{-13}$ m/s². The percentage bounds round upward. For lower speed endpoints take the positive part of the squared-speed excess before squaring, then the maximum across rings. At one width the lower limit exceeds the upper in both panels. **No single nonnegative local scale passes all five one-width boxes.** At two widths an interval remains in each panel. Both proposed scales still lie above it. The comparison tests the adopted continuation to this disk. A different source distribution, orbital response or radial dependence needs its own prediction.

From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/experiments/enclosing_survey/resolved
python -B "$d/compare.py" --verify
python -B -m pytest -p no:cacheprovider -W error -q "$d"
~~~

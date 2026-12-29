# Which later contacts did the early book constrain?

Ada and Bea receive the same signed sequence on their shared sample contacts. The optical model represents each signed code divided by 32,767 as a cosine moment of a normalized positive frequency measure, with at most one ADC code of error. An explicit measure fits every one of the 131,072 samples in each source preparation. Positivity also predicts signed readings on a disjoint later segment without using the fitted measure. [Signed pages](../signed-pages.json) · [Observer clocks and fingerprints](../concrete-spectrum.json)

## An existence certificate for the full books

Each entry in the packed file gives a frequency numerator over $2^{40}$ cycles per shared contact and a positive integer weight over $2^{30}$. The weights sum exactly to one in each arm. We obtained trial frequencies and weights from low radial modes of the mounted chamber, rounded and renormalized them, then checked the resulting explicit measure directly against the books. The certificate proves that the one-code tolerance and positivity hold together for at least one measure. The observed band bounds apply to every compatible positive measure. Many different mode lists can agree with the same books. [Packed witnesses](measures.json.gz) · [Band bounds](README.md)

| Preparation | Atoms in this witness | Maximum error including numerical allowances, rounded up |
|---|---:|---:|
| Fillable source | 532 | 0.681 ADC code |
| Already-full source | 61 | 0.686 ADC code |

For sample index $t$ and numerator $f$, the verifier first multiplies $tf$ exactly. It then rounds the phase to the nearest of $2^{20}$ points on the circle. This costs at most $\pi/2^{20}$ in cosine amplitude. It also allows an initial rate displacement of half a frequency bin, costing at most $\pi t/2^{40}$ at this index. The checker uses the largest $t$ and $22/7$ as an upper bound for $\pi$. With the frequencies fixed to the certificate values the rate displacement is zero.

Integer square roots enclose the sine and cosine of one grid step at scale $2^{88}$. Both lower endpoints give a rotation of norm at most one. Its error after a step is bounded by the widths of the two enclosures plus two units of fixed-point rounding. The checker verifies that the accumulated error over the full circle costs less than one table unit at scale $2^{29}$. Rounding the final table entry costs at most one more. A positive weighted average carries the same error. All comparisons against the codes use integers. The fit certifies compatibility without assuming the accuracy of an eigensolver.

## Predictions on previously unused samples

For the ideal cosine moments $C_t$, the magnitude of $C_{t+p}-C_t$ is at most $\sqrt{2(1-C_p)}$. Indeed the difference is the real part of the mean of $e^{2\pi i t f}(e^{2\pi i p f}-1)$, whose squared magnitude is bounded by the mean squared modulus. With $G=32767$ and $z_t$ the signed code, each individual forecast therefore obeys

$$
\max(0,|z_{t+p}-z_t|-2)^2 \le 2G(G-z_p+1).
$$

Choose the first largest signed reading among prefix indices 32,768 through 65,535. Its index sets $p$. Use the $p$ readings immediately preceding index 65,536 to predict the next $p$ readings. Neither the lag selection nor the bounds inspect the later segment. The retrospective test uses previously published books. Controls erase the later segment, reverse its sign, or substitute the other source's readings at exactly those indices.

| Preparation | Selected $p$ | Code $z_p$ | Later comparisons | Violations on true readings | Erased | Sign reversed | Other arm |
|---|---:|---:|---:|---:|---:|---:|---:|
| Fillable source | 32,808 | 30,548 | 32,808 | 0 | 14,348 | 22,993 | 17,142 |
| Already-full source | 53,166 | 25,954 | 53,166 | 0 | 6,143 | 23,151 | 12,763 |

Each count is a deterministic test on one sequence. It compares signed values across contacts of the same pair. A native emission law or a photon-counting probability would require additional measurements.

## A separate later prediction in each optical band

Use the positive optical filter $W$ of the [band reader](read.py) on a 16,384-bin grid with the same four centres and physical half-width $24/65536$. Write $B_t=\int W(f)\cos(2\pi tf)\,d\mu(f)$. Positivity and $\cos(2x)=2\cos^2(x)-1$ give $B_{2p}\ge 2 B_p^2/B_0-B_0$ and $B_{2p}\le B_0$. The signed $B_t$ can be negative. For each bank, select the largest estimated $B_p$ on the source-present prefix among delays for which both early filters lie wholly before sample 65,536 and the doubled-delay filter starts on or after it. The cosine coefficients use samples up to 16,382 contacts either side of their centre. Recompute each selected reading with integer coefficients and the same one-code and cosine-table errors as the band reader. The forecast takes the lower endpoint for the positive $B_p$ and the upper endpoint for $B_0$.

| Band | Selected $p$ | Predicted $B_{2p}$ lower bound, rounded down | Later filter reading, rounded | Absolute uncertainty, rounded up |
|---|---:|---:|---:|---:|
| Red | 40,986 | 0.307146 | 0.318924 | 0.000071 |
| $n=4$ | 41,041 | 0.044536 | 0.045060 | 0.000070 |
| $n=5$ | 41,012 | 0.014484 | 0.014970 | 0.000070 |
| $n=6$ | 44,432 | 0.006458 | 0.006940 | 0.000070 |

All four observed intervals meet their forecasts. Erasing the later segment, reversing its sign or replacing it with the already-full records violates every lower bound even with detector uncertainty. These later values use no words from the calibration prefix. Different filters can use the same later words. [Band-specific later test](held_bands.py)

Run `python3 -IB certificate.py` with NumPy in this directory. [Integer verifier and later-reading test](certificate.py)

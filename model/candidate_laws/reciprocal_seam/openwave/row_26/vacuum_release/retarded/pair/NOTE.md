# When can one neutral pair change another pair’s reading?

Owners **54 and 60** vary their exchange. Owners **218 and 241** count their own field comparisons, then ask whether their exchange is odd. A change appears at comparison 8, reverses sign between 13 and 14, and stays measurable in the simulated means at 15. Another switch with **the same increase of 0.48053717 exchange units** produces zero change in this response. The two comparisons separate the work from its electrical coupling to the probe.

[Four-word preparation and propagation](measure.py) · [Calibrations and all 1,000 terminal means](readings.json) · [Independent checks](test_neutral_pair.py)

## Two neutral switches

Use the complete, fully enrolled Level 4 sphere of release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256
<code>dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a</code>. Both selected seams border two hexagons. The [survey](../../sphere.py) places them at chart rows 6 and 12. This separation identifies the preparation. A measured proper radius would need a separate calibration.

Call the two contacts A and B. Each group has three colours of charge $+1$ and one lower of charge $-3$ in thirds. A switch exchanges the two endpoint stocks, leaving the others parked. The records list each initial assignment. The orientation is from the smaller to the larger owner ID.

* A vacancy exchanging with a colour writes one unit. A lower exchanging with a colour writes four. Denote the positive write magnitudes at A and B by $q,p$.
* In the control, A exchanges two distinct colours. The stocks differ, their charges agree and the write is zero.
* Each group has two words, indexed by $\sigma=\pm1$ at A and $\tau=\pm1$ at B. The transition from minus to plus writes the indicated positive amount. All four joint words have their own **combined** minimum electric field and the c5 transverse vacuum. The replay checks both directions of each native swap and the divergence equation after every write.

Prepare equal amplitudes on the four words with relative signs $\alpha,\beta=\pm1$ for the plus words at A and B. On separate copies read the initial swap parity of each group. If $d_A,d_B$ are the real transverse displacements for unit writes, the signed means are
$x_A=1-2P_{\rm odd,A}=\alpha F_A$ and $x_B=\beta F_B$, where $F_A=\exp(-q^2\|d_A\|^2/2)$ and similarly at B. Thus changing the sign at A changes the mean of its own exchange generator $(1-S_A)/2$ by $F_A$. The load cost is the same on the two words. This is an internal work comparison in the [material exposure units](../../resonant/RELEASE.md).

Give A the balanced dressed exposure $(1+i\epsilon S_A)/\sqrt{2}$ with $\epsilon=\pm1$ on separate copies. The two signs are available at positive exposures $\pi/2$ and $3\pi/2$ up to an overall phase. Park matter and advance the c2 field. At its $n$th comparison from enrollment, B records its odd probability $P_\epsilon(n)$. The c3 schedule pairs local records, and c6 counts them. Keep every material and field outcome. The quantity
$R_n=(P_+(n)-P_-(n))/2$ also equals the derivative of the probability at zero source exposure. Indeed $S_A^2=1$, so the exposure dependence is a constant plus a cosine and a sine, and this difference isolates the sine coefficient.

## The prediction from the pilot and the openings

Define $V_{\sigma\tau}=\|E_{\min,\sigma\tau}\|^2/108$, the longitudinal phase per field comparison with $\kappa=18$ and zero extra sector phases. Write $V_{\sigma\tau}=V_0+u\sigma+v\tau+w\sigma\tau$. If $L$ is the A,B entry of the longitudinal projector, the linear minimum-field solve gives $w=qpL/216$. For the [free field modes](../../../../row_27/pentagon_light/return_clock/path.py), put

$$
D_n+iW_n=\sum_j d_{Aj}d_{Bj}e^{in\theta_j},\qquad
X_n/2=W_n+nL/108.
$$

Then

$$
\boxed{R_n=-\tfrac12 x_Ax_B\cos(2nv)\sinh(qpD_n)\sin(qpX_n/2).}
$$

To see the interference, fix a final material word $(\sigma,\tau)$ before the probe. The parked A path has zero transverse displacement. The exchanged path has displacement $\sigma q d_A e^{-in\theta}$ and relative amplitude $i\epsilon\alpha$. The probe swap writes $-\tau p d_B$ and changes the final word to $(\sigma,-\tau)$. Only crossed terms between parked and exchanged paths survive the source sign difference. Their two vacuum overlaps contribute $F_AF_B\exp(\pm\sigma\tau qpD_n)$ with common phase $-\sigma\tau qpW_n$. Comparing the two probe words gives another phase $-2n\tau(v+\sigma w)$. Summing over the four final words gives the sine and cosine above. Odd probability takes minus half the signed swap response. The replay separately sums the eight coherent paths before the probe, testing all signs through comparison 24.

### Why there is no advance signal

Send a unit electric write at A as a separate pilot and call the electric reading at B after $t$ steps $e_t$. The c2 step gives
$E_{t+1}=2E_t-E_{t-1}-CA_F^{-1}C^TE_t/9$ with $E_{-1}=E_0$. Its longitudinal part is constant. Every transverse mode multiplies its initial electric amplitude by $\cos((t+1/2)\theta)/\cos(\theta/2)$. Summing from zero to $n-1$ gives $\sin(n\theta)/\sin\theta$. Since $\omega=3\sin\theta$ and the product of unit displacements is the transverse projector contribution divided by $36\omega$, this proves

$$
X_n/2=\frac{1}{108}\sum_{t=0}^{n-1}e_t.
$$

The replay uses integer numerators over $45^t$ and compares with the independent Collider step. The first nonzero pilot is $e_7=-10/9^7$. The parity response is exactly zero through 7. Omitting the longitudinal cross term would instead predict $-1.23\times10^{-6}$ already at 1 for the four-unit pair with both signs positive.

## Observed means and equal-work control

The table uses both positive preparation signs. Comparison 15 was reserved for the direct arm check after inspecting the pilot and modal factors. The transfer equation uses no fitted terminal probabilities.

| A write | B write | $R_{13}$ | $R_{14}$ | Predicted $R_{15}$ | Direct $R_{15}$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | +6.93e−10 | −1.81e−9 | −8.19067e−9 | −8.19070e−9 |
| 1 | 4 | +1.02e−8 | −2.63e−8 | −1.18098e−7 | −1.18098e−7 |
| 4 | 1 | +1.07e−8 | −2.79e−8 | −1.26235e−7 | −1.26235e−7 |
| 4 | 4 | +1.57e−7 | −4.07e−7 | −1.82696e−6 | −1.82696e−6 |
| 0 | 4 | 0 | 0 | 0 | 0 |

The change of sign comes from $D_n$. Reversing either preparation sign reverses $R_n$. The bins store odd probabilities in units of $10^{-13}$, indexed by comparison, source sign, probe sign, then exposure sign, each sign ordered minus then plus. Rounding contributes at most $5\times10^{-14}$ to the half difference. These are simulated ensemble means. The bounds condition on the chart, c5 field, preparation and exposures and exclude numerical error in the original means, sampling noise and calibration uncertainties.

For a stronger test keep B at $p=4,\beta=+1$. Choose the $q=4$ and $q=0$ preparations at A with equal classical probabilities. They occupy the same owners 49, 54, 60 and 63. Both comparisons below retain exactly the same probabilities of **all** sharp words. Let $F=0.96107434751616$ be A's four-unit gap.

1. Vary $\alpha$ from $+1$ to $-1$ in the four-unit block. Randomize the sign fairly in the colour block.
2. Randomize the sign fairly in the four-unit block. In the colour block vary its mean from $+F$ to $-F$ using sign lotteries.

Both raise the mean source exchange work by $F/2$. The control uses only the source's local parity calibration. All diagonal costs cancel in either comparison. The first raises $R_{15}$ by $1.82696\times10^{-6}$. The second leaves $R_n$ unchanged at every comparison, since the colour swap writes no electric flux. These two results follow by mixing the recorded banks.

This detector sees a causal interaction between neutral groups. The selected exchange work alone cannot predict its strength. To infer OW-26 the observers still need the active mass and a calibrated inward acceleration of freely released probes, with the inverse-square dependence and coupling derived on the same construction. The test has no free range reading.

From RER with its scientific environment and the adjacent Collider checkout run

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.pair.measure --verify
python -B -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/pair
~~~

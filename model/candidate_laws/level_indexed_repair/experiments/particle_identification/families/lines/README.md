# Can a detector tell three spectral lines from more?

**Ada and Bea independently reject a constant background plus any three steady sinusoidal lines in a calibrated optical record.** On four held windows of the fillable source, that rejection survives any error of up to six signed counts on *each* sampled word. Each observer also reads the already-full source control. There the test gives no exclusion at half-count accuracy. This is a positive check of the detector on a mounted Level 202 optical preparation. [Signed records and four-band comparison](../../../../openwave/MEASUREMENTS.md) · [Selection and held forecast](PLAN.md)

Take every third sample. All the retained samples are nine credits apart on Ada's clock and 21 on Bea's. The observers compare matching samples without assigning a common number of seconds to their ticks. For the fillable source their first samples are dated 17 and 41, respectively. The four analysis centres are retained-sample numbers 1024, 2048, 3072 and 4096, starting at zero. A second group uses 5120, 6144, 7168 and 8192. The archived signed pages verify both sequences. [Independent reader](read.py)

**Why four comparisons can rule out three lines.** Let y(t) be the signed word and d(t) its one-step difference, which removes a constant background. At each of four centres t form the four sums d(t−6j)+d(t+6j), with j from 0 through 3. A sinusoid of any fixed amplitude and phase contributes a row proportional to (1, cos(6ω), cos(12ω), cos(18ω)), where ω is its phase advance per retained sample. Three arbitrary lines therefore give a matrix of rank at most three. This statement permits arbitrary real frequencies between the Fourier bins. The argument uses only the selected interior samples, so the ends of the record need no periodic identification.

The observed matrix A has an exact rational inverse on the fillable source. If each signed sample can move by at most δ, each entry can move by at most 4δ. The maximum absolute row sum of the error matrix is at most 16δ. Any δ below 1/(16‖A⁻¹‖∞) preserves full rank. Both observers obtain these limits in detector counts.

| Source | First four centres | Held four centres |
|---|---:|---:|
| Fillable | 17.03426 | 6.48099 |
| Already full | 0.01105 | 0.02024 |

A single frequency with a varying envelope, source transients or a nonlinear receiver falls outside the three-steady-line comparison. The existing independently calibrated band test identifies specific optical frequencies. A line count alone cannot do that. The two observers report the same prepared signal.

A [second rest-phase measurement](offsets/README.md) uses two quadratures observed by station 2603 to predict a reading at Ada and Bea. Moving the sampling time distinguishes one mounted four-energy preparation from a single line. The same records [constrain a proposed electron–muon–tau triplet](offsets/GAPS.md) if each line contributes at least 1% of the signal.

## How this bears on the charged leptons

A spectrum claim needs a detector that could actually reveal a fourth contribution. The optical data supply a working control for a finite line-count test. Their measured lines belong to the mounted optical response. For charged matter one needs a preparation with independently measured charge and spin at rest and an attachment of the spectrometer to that same excitation. On a positive rest spectrum, [seven autocorrelation readings](MOMENTS.md) can count the visible lines exactly in a finite, resolved band or bound the weight outside three windows at finite precision. The cubic residual and its bound have a [finite proof](Lines.lean). This count concerns the modes to which the selected preparation couples. The lifetimes and decay channels of the muon and tau require explicit treatment when interpreting physical line widths. Predicting the individual masses from the law also needs a derivation of the transfer operator or its measured coefficients. [Scattering test for the mass ratios](../../joint/BEARINGS.md)

Run `python3 -IBS read.py` here to replay the stored observations.

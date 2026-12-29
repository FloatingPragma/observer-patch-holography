# Which frequency belongs to the outgoing field?

On one balanced mixture, Ada and Bea measure a higher-to-red **outgoing excitation frequency ratio of 1.3499492411–1.3499493827**. The independently calibrated spatial energy ratio on those same accepted fields is **1.3499349381–1.3499605531**. The two ratios agree within −10.70 to +8.38 parts per million when the energy ratio is divided by the frequency ratio. Both measurements exclude the nominal **1.350000** ratio of the two drive centres. [Original two-port exposure](../README.md) · [Observer records](books.json.gz)

### 2a, 2b · The measured detunings

Pass the original mixture through the same two fixed filters. Retain the actual s and d components offered to each spatial energy meter, verify all eight earlier words, and send normalized copies of each accepted field through a phase comparator. Its two output ports read opposite signs of the same quadrature. Neither response is computed from the spatial energy codes. The following signed differences are in converter counts, with gain 8,388,607. The dwells use the mounted instrument's time unit.

| Accepted port | Positive dwell 32 | Positive dwell 64 | Spectral mean above the port centre |
|---|---:|---:|---:|
| Red | +9,951 | +19,903 | 0.0000370701–0.0000370743 |
| Higher | +12,489 | +24,979 | 0.0000465247–0.0000465291 |

Reversing either dwell interchanges its two counts exactly. Reversing the relative phase of the balanced field, exchanging the two enriched mixtures, and using the corresponding pure input all repeat the occupied-port response. Reversing the higher input's d phase also repeats it. Blank and unresolved ports produce no normalized reading. On complete Level 4 and bounded Level 202 both observers decode the same 24 words. On Level 202 the eight exposures each used 429,574 payments and completed by Ada's credit 47,581 and Bea's credit 95,610. [Native acquisition](acquire.py)

### From the two counts to a frequency

At each fixed port centre let \(A=H-\omega_{\rm centre}\). Apply \(U_t=(I-itA/2)(I+itA/2)^{-1}\) to one arm. The squared norms of \((\psi+iU_t\psi)/2\) and \((\psi-iU_t\psi)/2\) give a difference of \(-\operatorname{Im}\langle U_t\rangle\). Dividing by \(t\) reads the mean of \(a/(1+t^2a^2/4)\) over the accepted spectrum. For the three-stage filter the absolute bias relative to mean detuning is bounded by \(t^2\gamma^3/(32P)\) on a normalized input, where \(P\) is accepted power. This follows from the pointwise bias at most \(t^2|a|^3/4\) and \(\sup_{x\ge0}x^3/(1+x^2)^3=1/8\). The reader includes converter rounding, the tridiagonal solve residual and the distance of the stored filter arrays from the ideal output. It intersects the two dwell bounds before adding the independently commissioned offsets from the common p reference. [Reader and error bounds](read.py)

For the spatial comparison, the reader uses one kinetic calibration, one potential calibration and the same reference codes in the numerator and denominator. At fixed values of the other inputs the ratio is linear-fractional in each variable, with a positive denominator. Its extrema therefore occur at corners of the calibration and rounding intervals. This comparison tests proportionality on two accepted ensemble spectra of the supplied chamber. Measuring the deposited energy of an individually frequency-tagged native absorption remains open. [Counted work at observer 3432](../../README.md)

### Why the two ratios agree in this apparatus

The mounted generator has diagonal entries $256+128\ell(\ell+1)/j^2-16V_j$ and nearest-neighbour entries $-128$ at radial bin $j$. Consequently its mean on any normalized field is exactly $256G-16B$, where $G$ and $B$ are the gradient and radial quantities measured at the spatial port. Its mean frequency offset in the supplied evolution units is the mean of this same generator relative to the common reference. This identity holds for every superposition in the mounted space. The two readouts and their errors independently test the apparatus against it. Continuous classical complex amplitudes give all these readings as well. To test quantization requires energy transfer in individual captures, with losses and missed captures counted on that preparation.

Run `python3 -IBS read.py` to audit the records and `python -IB acquire.py` in the reference-law environment to reproduce the archive.

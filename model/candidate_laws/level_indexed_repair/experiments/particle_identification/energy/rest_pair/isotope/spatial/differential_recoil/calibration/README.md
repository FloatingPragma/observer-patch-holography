# Why do the same kicks move the three packets differently?

**A second instrument predicts the unequal recoil before its velocity records are opened.** On copies of the red and higher radial packets, mix neighbouring bins equally and collect the two outputs. The reading predicts that the higher packet has **2.980–3.458 parts per million more radial recoil inertia** than the red packet. The velocity experiment gives **3.113–3.291 ppm** at the held kick. Their difference is consistent with a single kinetic coefficient to within 0.35 ppm in this comparison. The two original frequency settings also produce distinguishable signals in a source-blind spectral detector. [Velocity measurement](../README.md) · [Earlier spectral tags](../../../../../../photon/loss/work/frequency/colour_batches/blind_tag/README.md)

### What Ada and Bea receive

The first instrument uses two copies so that every radial bond enters once. On one copy it mixes bins (1,2), (3,4), and so on. On the other it starts with (2,3). In each pairing the signals are the total bright and dark output populations. Half of the summed bright-minus-dark readings measures \(C=\mathrm{Re}\sum_{\ell,j}\bar\psi_{\ell,j}\psi_{\ell,j+1}\). An isolated bin returns zero contrast. A pair with equal amplitudes gives \(+1/2\) or \(-1/2\) according to its relative sign. Reversing every second bin on the higher packet reverses the contrast and leaves the incident populations intact. [Acquisition and standards](acquire.py)

A separate instrument measures the signed survival amplitude at eight dwell times, before and after the alternating phase. It uses the original 24-bit converter. The two energies follow from the central derivative on delays \(j/2048\) for \(j=-8,\ldots,8\), with negative-delay values fixed by complex conjugation for the same Hermitian generator. The reader includes digitization, numerical allowance and the interpolation remainder bounded by \((8!)^2\,1280^{17}/(17!\,2048^{16})\) per energy. Both instruments send their words through the commissioned paid channel on complete Level 4 and bounded Level 202. [Plan](PLAN.md) · [Observer books](books.json.gz)

| Packet pair | Extra recoil inertia of the first, predicted by interference | Predicted by work | Measured by velocity, held kick |
| --- | ---: | ---: | ---: |
| Higher / red | 2.980–3.458 ppm | 0.967–6.203 ppm | 3.113–3.291 ppm |
| Red / sixth | 15.259–15.737 ppm | 12.595–17.831 ppm | 15.457–15.635 ppm |
| Higher / sixth | 18.478–18.956 ppm | 16.180–21.416 ppm | 18.659–18.837 ppm |

For the uniform nearest-neighbour generator with hopping \(-K/2\), grid spacing \(h\), and spatial phases \(\pm q\), the antisymmetric part of radial velocity is \(V_q=Kh\,C\sin(qh)\). The work done by the alternating phase is \(W_\pi=2KC\). Consequently a common \(K\) predicts \(V_{q,B}/V_{q,A}=C_B/C_A\), and uniform hopping predicts \(V_{q,B}/V_{q,A}=W_{\pi,B}/W_{\pi,A}\) even if \(K\) differs between packets on the same grating. All three pairings agree with both forecasts at both kick strengths. This explains why packets with one kinetic coefficient can have distinct effective recoil inertias. The measurements concern motion in the supplied radial apparatus. Coupling these instruments to a freely translating excitation remains open. [Earlier spatial work standard](../../README.md)

Run `python3 -IBS read.py` to check the intervals and both sets of velocity records. Run `python3 -IB acquire.py` in the reference-law environment to reacquire the books.

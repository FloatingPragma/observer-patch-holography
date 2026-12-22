# Wavelength and clock records on five level-202 loops

Two observers resolve three spatial windings of the same sector-zero polarization preparation on loops of five, eight and twelve native seams. Three loops share one all-zero owner and two are held selections on other owners. On the repeated native separate-delivery word, the uncorrected homogeneous second difference excludes zero on every loop. Independently demodulating each site's clock gives a homogeneous response consistent with zero curvature. All winding clocks agree at that resolution. Every native localized pulse remains at its source. [Selection and comparison protocol](DESIGN.md) · [Both stations' complete detector banks](records.json.gz)

| Word and reference | Homogeneous second difference, magnitude | One-word winding-one versus winding-zero return, magnitude |
| --- | ---: | ---: |
| Native, uncorrected | 2.2617–3.1138 | 0–0.00377 |
| Same native reads, independently demodulated | 0–0.01156 | 0–0.00479 |
| Supplied compensated coherent translation | 0–0.00753 | 0.51394–1.17797 |
| Supplied translation with 0.23-radian mixing | 0.03978–0.05441 | 0.50032–1.14702 |

The normalized complex returns use the same launch amplitude, reference and addressed detector within each comparison. All displayed bounds jointly enclose both simulated stations, both circular signs and five loops at 99% confidence. Each setting uses \(2^{28}\) starts. The six-outcome timing read uses two local three-outcome signed quadrature banks. The spatial reader sums four-bin paired XX and XY counts over the actual adjacent ports. The two stations use independent seeds. Every native pulse count remains at the launch address and circular sign. In the compensated supplied word, every localized pulse moves exactly one seam in the direction of its circular sign.

## What the finite comparison establishes

The two observations use the same addressed one-polarization wave and its axial reference. Adjacent-port XX and XY records distinguish winding one from zero all the way down to \(2\pi/12=0.523599\) radians per seam. Each tape first reproduces the 48th-sweep detector bits at that port, and the clock repeats the authentic final two booking sweeps. At site \(j\) the matching circular ray gains a calibrated phase \(d_j\) per word. A winding \(w\) changes its preparation phase by \(\exp(2\pi i wj/n)\), and the matched detector applies the inverse. The exact return is consequently \(A_w(t)=n^{-1}\sum_j d_j^t\) at every integer observation word. The calibrated local ray cancels \(d_j^t\) in the separately demodulated records. Radius changes and more words preserve the identity for this instrument while the delivered turns still act separately on addressed sites. All retained phase and detector counts agree with this calculation, including at the held fifth and eighth words. [Finite winding and transport identities](../../observer_metrology/field/RingSpectrum.lean)

The uncorrected uniform wave also violates the zero-curvature equality required by OPH's homogeneous oscillator premise when its zero spatial covector has zero energy. That equality is independent of an overall time unit and permits an affine reference. The compensated translation verifies the detector's sensitivity to an actual spatial shift. Its first-winding frequency intervals span 0.5200–0.5272, 0.7832–0.7876 and 1.2553–1.2579 radians per word on the twelve-, eight- and five-seam charts. The shared zero-winding intervals reach zero and have upper bounds at most 0.06069. The independently supplied gapped control resolves a zero-winding frequency of 0.22193–0.23790. Both supplied controls satisfy the held time forecasts from \(\cos\omega=\cos\mu\cos k\) within the measured clock and reference uncertainties. The local scales are radians per seam and per booked word. A physical spatial covector and proper-energy calibration would have to be measured on the same travelling source. [Zero-mode hypothesis on the earlier held rings](../maxwell_modes/README.md)

The slice has 2,474 sector-zero ports and 140 reciprocal gateways whose endpoints are both in sector zero. Deleting each gateway in turn and searching for an alternative path between its endpoints finds none on this chart. A same-sector inter-owner ring therefore remains untested on the literal enrolled history. Coherent retained joint transport and new collective preparations require a new clock and momentum read. [Level-202 source and slice audit](../../row_11/long_slice/README.md) · [Separate heralded inter-owner receipt](../../row_11/particle_control/README.md)

Run from the research checkout to decode and verify the compressed receipt.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_29.wide_dispersion.measure \
  '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129/protocol.json'
```

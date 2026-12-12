# Do the pulse readings require selecting the source contact?

**The predicted timing and bearing effects persist when every contact exchanges at each field step.** There is also an equal-work control. Switching two colours raises the total work by exactly the same amount with the same charge statistics. Its first-order optical effect vanishes. The energy difference alone does not determine either reading.

[Calculation](measure.py) · [Every window](readings.json) · [Checks](test_full.py) · [Direct path](bypass.py) · [Path readings](bypass.json) · [Earlier and later pulse edges](../front/README.md)

## Two observers and six timing windows

Use the same two four-stock preparations and [signed light tours](../README.md) on the fully enrolled Level 4 chart, release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. The two receivers compare local sequences of magnetic readings ordered by their own c3 and c6 clocks. For the two-part pulse, the second circulation is an independently supplied field displacement, since a colour which is free to move need not still be at the sender. The single tour completes before release.

Set the blank template $f$ at each of the seven receiving channels to the arithmetic mean of the two signed responses in the one-exchange experiment. The [odd-amplitude identity](../../README.md#why-the-pilot-readings-suffice) makes this equal to the copied-word response. Compute a central difference $g$ on records 6 through the chosen stop using the adjacent samples. Remove from $g$ its projection on $f$ to give $h$. Use weights $w=-h/(h^T h)$. The reader reports zero on a gain change and $t$ on $f-tg$. It measures a component of the waveform in units of one comparison interval. A broadening or other shape change can also contribute.

The central channel supplies timing. The six neighbours measure timing with their own weights. Start with their blank falling-zero times $t_j$ and form the first angular harmonic $z=\sum_j t_j e^{ij\pi/3}$. The linear change of the fitted normal in radians is $\operatorname{Im}(\sum_j\delta t_j e^{ij\pi/3}/z)$. The signed turns below point inward relative to the [source pilots](../README.md). The alternatives for the last record were inspected together. Signs agree at all six stops 16, 18, 21, 25, 31 and 36.

| Tour | Receiver | Delay coefficient at stop 21 | Angular coefficient in degrees |
|---|---:|---:|---:|
| One loop | 429 | 0.11023 | +1.9931 |
| One loop | 9 | 0.11023 | −1.3892 |
| Opposite second mark | 429 | 0.09237 | +2.0450 |
| Opposite second mark | 9 | 0.09237 | −1.5190 |

These are differences divided by the common material exposure per field step. For example the average signal from the single balanced exchange gives the first timing coefficient divided by 48. The all-contact prediction uses a much weaker exposure and a finite bound below. It is too small for the original rounded magnetic output to resolve directly.

## What the local energy predicts

Let $H$ be the simultaneous exchange generator of the [internal release](../../../../row_26/vacuum_release/resonant/RELEASE.md), this time retaining the fixed distinct colour labels. Run $\exp(-i\delta H)$ before every free field step. At zero exposure only the 512–768 contact connects two occupied alternatives with a nonzero electric write. Its first derivative of the signed population is the same as the population contrast at a balanced isolated exchange since the interference term is proportional to $\sin\delta$. The other sites cannot contribute a signed first-order current. Thus the derivative of the high-minus-low waveform is the full [pilot convolution](../README.md), without the random-slot factor $1/48$. It is also 48 times the signed difference of the one-exchange waveforms. This provides two routes to the answer. Only the dark energy calibration and the unit-write pilots enter the first route.

**Matched work.** The three occupied adjacencies give 1.5 in the diagonal for distinct labels. Six exits give 51. In the original pair the two energies are $52.5\mp D/2$ where $D=F_4$. In the control choose $L$ or $R$ with equal probability. On $L$ put real coherence $\pm D/2$ between the two colour placements on 768–1024, with equal populations within that branch. On $R$ do the same on 256–512. Each is a positive two-word mixture. The only coherent swap now writes zero electric charge. All charge and field marginals agree with the originals, the exchange energies still equal $52.5\mp D/2$, and the first-order light contrast vanishes. A 50–50 mixture of the original high and control low, compared with the original low and control high, gives the same work 52.5 and opposite first-order changes relative to the common mean. The spatial distribution of stress need not agree. This test excludes a response specified by total work alone for these preparations.

## Finite error on the full contact program

Use $\delta=2^{-42}$ per step. Propagate every electric write to one unit-area magnetic receiver by the free c2 step. Its impulse coefficient has absolute value at most $2/\sqrt3$. In a mode the magnetic amplitude from a unit electric impulse is bounded by $1/\sqrt{1-\lambda/36}$ with $\lambda\le9$. Orthogonal mode changes preserve this norm. Longitudinal impulses are silent.

Although a field operator itself can be unbounded, the difference added by a material interval is the integral of its current. For the one terminal reading the weighted current is bounded by $12\cdot4\cdot(2/\sqrt3)/2<28$. Indeed each word has at most twelve neighbours, each electric write has magnitude at most four and its swap coefficient is one half. The row and column bounds agree. Removing the common phase 54 gives $\|H-54I\|\le54$. At accumulated exposure $s$ the distance from the unexposed evolution is at most $54s$ by unitarity and telescoping, including intervening fixed field pulses. The error in a current expectation is at most $2\cdot28\cdot54s$. Integrate up to $n\delta$, take the two source signs and the half-difference of optical signs, and divide by $\delta$. The error per terminal reading is at most $3024 n^2\delta$.

The receipt multiplies that allowance by the sum of absolute reader weights and propagates the [independent gap interval](../../../../row_26/vacuum_release/resonant/README.md) through the pilot prediction. It adds $10^{-10}$ per terminal coefficient for rounded pilots, finite output bins and numerical evaluation. In a convolution of at most 37 terms with $|G|<1$, the sine is 1-Lipschitz and each pilot bin has half-width $5\times10^{-14}$. The independent 48-fold difference uses at most 48 output bin widths. The numerical calculations use double precision. The quoted envelopes are conditional on the input calibration. At stop 21 in the single-loop forward test, the coefficient is between 0.11022 and 0.11024. The matched-work control has magnitude below 0.0000065.

## Does the direct pulse change away from the source?

Move the sender and receiver to faces 34 and 18. Their four-link chord runs past 21. At both ends the central descending zero is at 10.49811. The last sample used in the seven bearings is at 14. The nearest possible return through 512–768 needs nine comparisons in and at least eight out. Thus the entire direct reading is unchanged in the one-exchange experiment and at first order in the all-contact program. A later source-dependent component does arrive. This support argument uses the shortest dual paths and the one-link c2 stencil. It concerns the sign contrast on the stated initial chart.

To check sensitivity, increase the two kinetic weights on the inner side of the chord at 22 and 40 by 5% on control copies only. The central reading moves to 10.52927 and the bearings change by opposite turns of 0.740°. The weights are an instrument challenge. The neutral source has not been shown to cause that change. An extended gravitational contribution shared between source signs would cancel from this experiment.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.all_contacts
python -B -m "$p.measure" --verify
python -B -m "$p.bypass" --verify
~~~

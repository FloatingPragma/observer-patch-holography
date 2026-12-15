# Does the change in the reply require a longer light time?

**No. The relative strengths of the replies at two material stops change while both field legs keep their calibrated taps.** P can detect a deliberately delayed incident pulse with the same apparatus, even when the material susceptibility is unknown.

[Two field writes and the cancellation test](test_incident_delay.py) · [Material replies](incident_return.md) · [Recorded coefficients](incident_return.json) · [Independent field taps](fork_light.md)

## 2a · Change the observation time separately from the material duration

Use the same P 1549354416, joined charged release and supplied clock alignments on the Level 202 [registration](joined_light.md). Use fresh copies and subtract a frozen-material copy with the same incident history. Call the half difference for opposite incident signs at P0 after the **first** outgoing field write Kₙ, for n continuing material records. In all comparisons retain every attempt.

The two [material stop readings](incident_return.md) at 8 and 9 have a useful phase representation. For two positive taps a,b indexed j,j+1 the negative derivative of the phase of
\(a e^{-ij\omega}+b e^{-i(j+1)\omega}\) at zero equals \(j+b/(a+b)\). This is a statistic of measured coefficients. For K₈,K₉ it rises from 8.69058485 to 8.69066191 on the two first-cosine arms. These are two durations of an intervening experiment.

**Keep n fixed instead.** Read P0 after one or two outgoing field writes. Difference the second reading from the first to isolate the second increment. For every terminal layout, the material addition to the curl is (4T s) where s is the G3 incidence. It gives the same kick (-4Ts/3) before each outgoing step. The two impulse taps at P0 from s are (1/3,175/432). Subtraction cancels the earlier incident field and hence the two signed increments are exactly

    Kₙ (1, 175/144).

Their phase statistic whenever Kₙ is nonzero is **494/319 field writes**, independent of the material. The full outgoing pulse shape factors in the same way at all available writes. A factor depending on n and on the source can change the two-duration comparison at fixed field delay. A single detector gain for both durations cannot explain that change.

## 2b · An independent test of a one-write offset

Allow **two** incident field writes with matter held. Keep the release start fixed. On write 2 P supplies the usual signed displacement 3σ at P0. Also supply 216σ at P8, either on write 1 or delayed to write 2. The large second amplitude compensates the weak P8 tap. This is an extra supplied control with no claim about preparation cost.

By reciprocity the first two P8-to-G3 taps are \(0,-1/216\), and the first P0-to-G3 tap is \(1/3\). The test checks that the electric changes at both writes are integer sums of closed face boundaries. The only tree shifts are opposite on GH and GI.

* P8 on write 1 gives a net shift of zero at release. Although the exterior differs, the internal flux and hence every material probability agree for both signs. The subtracted signed return vanishes.
* P8 on write 2 gives the original unit shift on GH and its opposite on GI. The full Kₙ returns. Neither case needs an assumption of linearity of the material response. The fixed exterior can add only a common phase within each trial.

P can check a random delay without using a colour label. Delay P8 by one write on an independent fraction λ of trials, keeping the same probability for each sign. Divide the new contrast by Kₙ on late-only copies of the **same** preparation. The ratio gives λ exactly, including at n=8 where K₈ exceeds .008 on both arms. With errors bounded by ε in each contrast, the ratio error is at most (2ε/(.008-ε)), below 1/3900 at ε=10⁻⁶. These are simulated precision targets.

This distinguishes the specified timing intervention given independently calibrated pulse amplitudes, identical holds, stable gains and the two allowed timing histories. Changing a launch amplitude could spoil cancellation too. Unobserved delay elsewhere compensated by a change of transducer response is still possible. A physical time or bending prediction requires independent clock and directional calibration across the handoffs. The phase statistic alone supplies neither.

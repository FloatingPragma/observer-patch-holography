# Can a random allocation be read one corner away?

**2a and 2b · Eight settled Counter trials.** The signs resolve the
direct momentum comparison at the source. They leave the displacement
signal one active write later at separate corners **unresolved**. The
predicted response, no response and a reversed response all survive
the test. This is a follow-up on the [same archived bookings](COUNTER.md).
No launch, new trajectory or matched simulator copy is used.

[Reader](echo.py) · [All eight receipts and results](echo.json) ·
[Checks](test_echo.py)

## The comparison

Home 0 and the last home, 79 or 319, verify the same active reports.
The clock here is the source and receiver's next active comparison round
on the matched journals. We use the first 256 rounds or stop, whichever
comes first. All eight settlements finish before the cap.

Use every odd-total contact that is **third at both homes**. Let
\(\sigma_e=\pm1\) be the sign of the opening contrast, positive when
the lower home gets the larger load. Order corners as in the
[chart](../unison/round_screen/geometry.py). For each selected contact
\(e\) put \(g_e=G_{e,:}^T\), where \(G\) is the signed comparison
matrix. In one write \(t\), stack all these columns as \(2B\). The
observed momentum impulse is
\[
 F_t=G^TJ_t=F_t^0+B\sigma .
\]
Take all odd contacts, including those with zero transfer. Changing
one sign changes the signed transfer by one and merely swaps the two
output loads. These homes have no further contact this round, so all
other transfers, the stop flag and the existence of the next write
are invariant. Conditional on the preceding history and other signs,
the retained signs are independent and fair. The contrast cancels
the signal and is independent of the opening mean errors. Conditioning
on later survival or next-write decisions could destroy this property.

Restrict the output to corners adjacent to exactly one endpoint of at
least one selected edge. Exclude every selected endpoint and every
common neighbour of the two ends of any selected edge. In particular
the receiving corner belongs to neither source face for a contributing
edge. Let \(P\) zero the excluded rows. With the [measured shares and
calibrated operators](COUNTER_BOUND.md), form before the signs
\[
 H=-h^2 P K_t D_t B,\qquad h=s=1/3 .
\]
The target is the coefficient of \(H\sigma\) in the compensated rate
increment below. The calculation uses reports from the shared journal.
A response to a single remote detector in isolation, an elapsed
proper-time delay and a gravity measurement are outside this test.

## Why the adaptive correction matters

Write \(r_t\) for the noisy rates and \(x_+\) for the mathematical
position argument after the drift. The [instrument](MEMORY.md) gives
\[
 r_{t+1}-F_{t+1}-r_t
    =-\tfrac h2(K_t+K_{t+1})x_++\text{recoil and rate errors},
 \qquad x_+=x_t+hD_t p_t+\text{drift error}.
\]
The momentum \(p_t\) entering the drift contains \(B\sigma\).
The controller can change \(K_{t+1}\) through \(r_t\), and next load
impulses can also change. The *measured* \(F_{t+1}\) is subtracted
using the prescribed impulse calibration. To keep the \(K_t\) response,
add \((h/2)\widehat{(K_{t+1}-K_t)x_+}\).

For clarity, if the edge shares and diagonal potential in \(K\) are
\(a,V\), use the linear reader
\[
 {\cal R}_{K}(y,z)=G^T\operatorname{diag}(a)y+
                       \operatorname{diag}(V/m)z .
\]
The edge means \(y\) read \(Gx\), the pins \(z\) read \(mx\).
Coefficient differences define \({\cal R}_{\Delta K}\). The closing
reports at \(t\) and opening reports at \(t+1\) read the same positions.
Use their averages for the added term. Their imprecision is independent
of the rate errors and the contrast signs. This does not require
access to \(x_+\).

Even the **variance** of that correction would depend on the signs.
Given the new decisions its fresh error covariance is
\[
 C=\frac{h^2}{8s}
 \left[G^T\operatorname{diag}((\Delta a)^2)G+
               \operatorname{diag}((\Delta V/m)^2)\right].
\]
Add the Cholesky factor of \(cI-C\) times the measured pin difference
\(\sqrt{s/2}(z_t^{\rm close}-z_{t+1}^{\rm open})\). This difference
is independent standard normal, independent also of the averaged
errors. We use
\[
 c=\frac{h^2\delta^2}{8s}\left[2\Gamma+
                   (m+\Gamma/(2m))^2\right].
\]
Indeed \(|\Delta d_i|\le\delta=1/(2M)\) and
\(|\Delta V_i|\le\delta(m^2+\Gamma/2)\) by the neighbour bound.
Also \(\|G\|^2<2\Gamma\) since equality would require opposite values
on every edge of a connected triangulation. The resulting correction
error has the same Gaussian law for all sign assignments. This uses
the stated independent Gaussian meter calibration on continuous
reports. It does not establish the same identity after quantization.

**A baseline independent of the randomized signs.** To reduce noise,
add \(h\widehat{K_tx_t}+h^2K_tD_t p^0\), where
\[
 p^0=r_{t-1}+F_t^0-\tfrac h2
                \big(\widehat{K_{t-1}x_t}+\widehat{K_tx_t}\big).
\]
Use the current opening and previous closing averages in the hats.
At the first write use the opening alone and omit \(r_{t-1}\) and
the preceding kick. Centre the current loads by replacing each
selected gain by the midpoint of its two legal values. No current
source rate is fitted or subtracted in this baseline.

Call the resulting masked vector \(U\). Under the calibrated law,
\(U=H\sigma+\epsilon\), with the conditional distribution of
\(\epsilon\) independent of the retained signs. This follows by
substitution above. The sign-dependent change in stiffness cancels,
the new imprecision has constant covariance, and the remaining
pre-sign signal and other errors are independent of the signs. In
particular
\[
 E[(H\sigma)^TU\mid\text{pre-sign context}]
       =\operatorname{tr}(H^TH)
       =E[\|H\sigma\|^2\mid\text{pre-sign context}].
\]
This gives an unbiased estimating equation. The ratio of random
totals carries no unbiasedness guarantee. The result concerns a
contrast with the two specified paths removed. The **total** effect
of a changed load decision also includes those paths.

## Resolution and controls

Of 1,354 terminal odd contacts, 1,340 have a next active write.
There are 266 contributing windows. The mask leaves 1,338 signs
with nonzero columns, 5,809 receiving corner-writes and 6,512 nonzero
sign-to-corner pairs. Multiple signs can contribute to one reading.

For example L1-2302 write 1, edge 64, has corners 13 and 16 and
sign −1. At corner 5 the predicted sign contribution is −0.07441.
The compensated reading from the next comparison is +1.09021.
Across all histories the unadjusted cross product after removing only
the next load is −13.101. After the switch correction, variance match
and baseline the cross product is **2.389**. The summed predicted
sign variance is 8.111 and the realized \(\sum\|H\sigma\|^2=7.895\).
The ratio 0.303 is poorly resolved.

For a fixed coefficient \(\beta\), test the hypothesis that
\(U-\beta H\sigma\) has a sign-independent conditional law. Write
\(c_t=H^T(U-\beta H\sigma)\),
\(X=\sum_t\sigma^Tc_t,\ V=\sum_t\|c_t\|^2\).
Within a write, conditioning on this residual leaves the sign vector
fair. The product of the corresponding coshes bounds the exponential
moment by \(\exp(\lambda^2\|c_t\|^2/2)\). Within either write parity
successive two-write windows do not overlap. Iteration gives
\(E\exp(\lambda X_p-\lambda^2 V_p/2)\le1\) for each parity \(p\),
using zero scores after stopping. Cauchy–Schwarz combines them to
give \(E\exp(\lambda X-\lambda^2 V)\le1\). Mixing over a standard
normal \(\lambda\) yields an e-value of expectation at most one with
\[
 \log e=-\tfrac12\log(1+2V)+\frac{X^2}{2(1+2V)} .
\]
At the individual 5% level rejection needs \(\log e\ge\log20=2.996\).
This conservative check allows shared receivers and overlapping
windows. It tests the stated conditional law, a stronger hypothesis
than a mean alone. The comparisons are exploratory and have no
joint multiplicity adjustment.

| Comparison | Reverse, \(\beta=-1\) | Zero | Predicted, \(\beta=1\) |
|---|---:|---:|---:|
| Separate corners one write later, log e | −1.78 | −2.28 | −2.15 |
| Source corners in the same write, log e | 102.36 | 34.04 | −4.18 |

For the delayed zero hypothesis \(V=49.61\), so at this realized
scale rejection would require \(|X|\) about 32.6. The predicted
signal is much smaller. A simultaneous off-source negative control
uses \(P(r_t-p^0)\) in place of \(U\) and gives log e −2.07 at zero.
The direct positive control was added after examining the delayed
scores. It uses \(r_t-p^0\) with \(B\) in place of \(H\), on the
same windows including all their eligible signs. Its cross product
is 768.31 against realized scale 714.09. These signs distinguish
the direct source response. The observations leave its subsequent
propagation open under this detector.

## Further settlements

On [eight more settlements](echo_repeat.json) the same detector rejects no direct response at the source (log evidence 38.14). The three off-source possibilities still survive. The [calibrated all-transfer comparison](ARRIVAL.md) asks a different question of both panels.

## Replay

From the repository root the reader prints the report. The tests
recheck one archived receiver pair, the two-sign shared-receiver
identity, and a matrix example where omission of the switch correction
gives a wrong contrast.

~~~sh
python -m model.candidate_laws.unison_dwell.echo model/candidate_laws/unison_dwell/records
python -m unittest model.candidate_laws.unison_dwell.test_echo
~~~

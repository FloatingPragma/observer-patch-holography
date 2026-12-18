# Calibrating a pin with two readings of the same position

**2a · On the delivered histories, the receiver can estimate the position meter precision s and the product of drift h and pin gain m.** For Weave on 320 homes the product is **0.06177** with an individual 95% interval of **0.06086–0.06268**. The reference Arc histories give **0.06362** with interval **0.05904–0.06820**. The calculation needs neither a round geometry nor an initial thermal law. Separating h and m requires more assumptions about detector disturbance.

[Decoder](pin.py) · [Sufficient sums, estimates and both receipts](pin.json) · [Checks](test_pin.py) · [Measurement sequence](../unison/candidate.py)

## What the homes compare

Home 0 and the last home (79 or 319) reconstruct each stopped history from delivered packets. Count each originating home's active writes. Use every unlaunched L1 and L2 booking below. There are no added time samples at delivery or sealing.

* [Reference Arc without a pulse](https://floatingpragma.ai/experiments/lss202-data.html#arc-unforced) uses release 20261218-unforced-v1, L1 seeds 1802, 2802, 3802 and 41002 and L2 seeds 1803, 2803, 3803 and 41003. The reader checks [the unforced manifest format](../unison/round_screen/spectra/quiet.py), file hashes, receipts and zero launch column.
* [Weave](manifest.json) uses L1 seeds 7302, 8302, 9302 and 17302 and L2 seeds 7303, 8303, 9303 and 17303. This is a follow-up using the same settlements as the [source test](MINORITY.md). The receiver checks the three file digests and both receipts. Weave remains under investigation. Arc is the reference and the final law is open.

The two laws differ in their applied forces and hands. The calibration assumes the same additive Gaussian readout form and a spatially uniform drift in each tested group. All forces can enter the middle momentum. Under the ideal instrument the opening load contrast uses the difference of two equal-precision readings. Its error is independent of the opening mean error. Conditioning on the initial labels, comparator contrasts and hand signs fixes the load stop and leaves the remaining meter errors independent. The test does not select on a later rate, pin or duration. The group sizes and usable comparisons are fixed after this conditioning.

## Duplicate readings measure the noise

At write t let \(O_t,C_t\) be the opening and closing vectors of pin readings, and \(r_t\) the middle rates. Only the position argument is needed to match the closing of t and the opening of t+1. No displacement intervenes. The same is true of each closing edge and the mean of the next two opening reports on that edge. Each difference is pure centred Gaussian error with variance \(2/s\). All differences use disjoint measurement errors, including consecutive boundaries. Each shared edge contributes once using the receiver's agreed copy.

For N differences with squared sum W, \(sW/2\) has the chi-square law on N degrees of freedom. Estimate s by \(2N/W\) and invert the central interval. The JSON gives separate pin and edge estimates as well as the pool. Pooling assumes equal precision of the two detector families in their own numerical units.

## Product from the measured displacement

For the argument only, let p denote the momentum immediately before a rate read. A rate is \(r_t=p+\eta_t\), and
\[
 C_t-O_t = hm p + m\zeta_t + \epsilon^c_t-\epsilon^o_t .
\]
The fresh independent scalar variances per coordinate are \(1/(2s)\) for rate imprecision, \(s/2\) for drift disturbance and \(1/s\) for each pin imprecision. Thus at \(a=hm\)
\[
 C_t-O_t-a r_t=m\zeta_t+\epsilon^c_t-\epsilon^o_t-a\eta_t,
 \qquad \sigma^2=2/s+m^2s/2+a^2/(2s).
\]
The reader never estimates p. The cancellation includes the signed transfers and any earlier waves.

Beginning at write two, project onto the previous rate vector divided by its norm, or the first unit vector for a zero rate vector. Call the projected difference and current rate D and R. At the true a, each \(U=D-aR\) is Gaussian with the same variance conditional on everything used in the preceding direction. Since that conditional distribution is constant, the projections are independent across writes. The direction can depend on earlier errors. Conditioning on the entire realized sequence of directions would invalidate this argument.

For n projections report \(\sum D/\sum R\), the zero of the projected sum. It need not be unbiased. Test a candidate with
\[
 t(a)=\frac{\sqrt{n-1}\sum U}{\sqrt{n\sum U^2-(\sum U)^2}}.
\]
At the true coefficient this has Student's law with n−1 degrees of freedom. Invert the two-sided test over all real a, retaining even disconnected or unbounded sets. No variance value or prior gain enters that inversion.

| Law and level | Writes | Projections | Pooled s [95%] | hm [95%] |
|---|---:|---:|---|---|
| Arc L1 | 76 | 72 | 0.33880 [0.33016, 0.34755] | 0.13909 [0.11264, 0.16595] |
| Arc L2 | 357 | 353 | 0.33384 [0.33189, 0.33578] | 0.06362 [0.05904, 0.06820] |
| Weave L1 | 64 | 60 | 0.33177 [0.32251, 0.34117] | 0.09965 [0.06748, 0.13247] |
| Weave L2 | 1,111 | 1,107 | 0.33336 [0.33227, 0.33446] | 0.06177 [0.06086, 0.06268] |

### Wrong-pin controls

Only now compare the [registered settings](../unison/round_screen/law.py) with the estimates. They give s = 1/3 and \(hm=\sqrt{1.5}/(6\,2^L\sqrt{5\sqrt3/(4\pi)})\), or 0.12294 and 0.06147. The controls use zero, reversed sign and the product from the other level. Entries are signed Student statistics.

| Group | Registered | Zero | Reversed | Other level |
|---|---:|---:|---:|---:|
| Arc L1 | 1.22 | 9.26 | 13.52 | 5.66 |
| Arc L2 | 0.92 | 24.12 | 37.40 | −23.06 |
| Weave L1 | −1.43 | 6.00 | 11.40 | 2.37 |
| Weave L2 | 0.65 | 62.65 | 68.55 | −62.57 |

The other level misses each separate interval. Weave L1 is the weakest distinction (two-sided p = 0.021). These are individual tests, with no adjustment across controls. The numerical output marks tail underflow with a null p. This comparison tests two specified calibrations. It does not force the power of the size dependence or prove a common geometry.

Dropping each group's longest trial as a sensitivity check leaves Arc L2 at [0.05672, 0.07021] and Weave L2 at [0.05397, 0.06786] for hm. Arc L1 then has only twelve projected differences and its interval includes zero. Weave L1 retains [0.06605, 0.15059]. No trial was removed from the main estimates.

## How far the recoil law splits the product

This additional analysis assumes the stated relation between s, drift disturbance and rate error. Within each trial of T writes set \(Z_t=(C_t+O_{t+1})/2\) for the T−1 interior boundaries. At the true a the T−2 differences
\[
 Z_t-Z_{t-1}-a r_t\quad(2\le t\le T-1)
\]
consist of independent drift and rate errors with combined variance \(q=m^2s/2+a^2/(2s)\), plus the first difference of independent boundary errors of variance \(1/(2s)\). Their time covariance is \(qI+DD^T/(2s)\), where D here is the first-difference matrix. It is independent across corners. An orthonormal sine transform of type I diagonalizes this covariance with eigenvalues
\[
 q+\lambda_k/(2s),\qquad \lambda_k=4\sin^2\!\left(\frac{\pi k}{2(T-1)}\right).
\]
Keep the lowest \(\lfloor(T-1)/16\rfloor\) modes of each trial to reduce the contribution of differenced imprecision. A short trial with no such mode stays in the preceding comparisons. This is a temporal noise calculation and uses no spatial eigenfrequencies.

For transformed differences F and rates R, sum \((F-aR)^2/(q+\lambda_k/(2s))\) over these modes and corners. At the true parameters this has the chi-square law with one degree of freedom per retained scalar. Allocate error 0.05/3 to each of the s, a and this last comparison within one group. For fixed q, the last sum increases with s and is convex quadratic in a. Compute its minimum and maximum over the first two intervals. Both extrema decrease with q. Keep q when the resulting range intersects the central chi-square interval. Bound \(m^2=2(q-a^2/(2s))/s\) and \(|h|=|a|/|m|\) by interval arithmetic. The union bound gives at least 95% coverage for the resulting group bounds in this ideal model. No independence between these three tests is needed.

| 320-home group | Scalars | q | Absolute m | Absolute h |
|---|---:|---|---|---|
| Arc | 3,402 | 0.00927–0.01722 | 0.1103–0.2715 | 0.2137–0.6275 |
| Weave | 10,854 | 0.01040–0.01282 | 0.1630–0.2100 | 0.2889–0.3856 |

The bounds are rounded outwards. On both L1 groups the conservative lower bound for absolute m is zero. Weave L2 also loses this positive lower bound without the 934-write run. The product alone cannot separate the factors. If drift disturbance is allowed a different strength, the last comparison measures a combination of noise and gain and the separation need not hold. These are detector units. The pin measurement gain and the restoring force are distinct hypotheses. No force coefficient, proper time, rest mass or absolute ruler follows here.

## Reproduce

Supply the directory containing the eight L1 and L2 unforced Arc folders, each with its run manifest and three record files. The [quiet campaign](../unison/round_screen/spectra/quiet.py) names the bookings. From the theory repository root run

    python3 -B -m model.candidate_laws.unison_weave.pin /path/to/natural
    python3 -B -m pytest -q model/candidate_laws/unison_weave/test_pin.py

The [tests](test_pin.py) compare hidden-input cancellation against explicit errors on an unrelated artificial preparation, invert Student tests including unbounded sets, check the sine calculation with a dense covariance eigensystem and replay a Weave receipt. The [output](pin.json) includes the per-trial sums needed to repeat the statistical calculations without reopening the archive.

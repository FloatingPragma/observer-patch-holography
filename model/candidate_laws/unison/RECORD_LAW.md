# Which recorded measurements admit the wave description?

**2a · Every decision on one specified set of reports.** Consider the first 32 active passes of a 1,280-home Unison sphere, keeping its first eight nonconstant spatial modes. Each pass supplies an opening difference, a rate and a closing difference per mode. For any event defined by these 768 numbers together, the repair instrument and the continuous-time scalar wave instrument below give probabilities differing by at most **0.033** on each of the three archived allocation paths, under the stated calibration and numerical checks. This includes nonlinear decisions and adaptive use of the available reports. The bound for the complete 167-pass record on the same band on seed 3804 is 0.156. With all 27 long modes for that whole run, the bound reaches one and says nothing.

[Comparison plan](RECORD_PLAN.md) · [Record likelihoods](record_law.json) · [Frequency enclosures and probability bounds](enclosure.json) · [Gaussian reader](record_law.py) · [Spatial check](enclosure.py) · [Independent dense tests](test_record_law.py) · [Bracket tests](test_enclosure.py)

## What comes from the observers

These are reused records. Home 0 and the last home agree on the active digest. The reader verifies the transactions, obtains the load kicks from those transactions and the chart from the received faces. It uses the recorded average of the two opening differences, the recorded corner rates and the closing differences. Project the two differences on Bv/√k and the rate on v, for each normalized eigenvector v of BᵀB with 0 < k < the stated cut. The comparison is made after delivery. A pass is one active write at the source. The records in each prefix precede or include the last repair. The separate [online forecast](INTERPRETATION.md) identifies when predictions could actually be issued.

Condition on the opening loads, ballots and split contrasts. The [instrument identity](FIELD.md#one-pass-and-one-clock) makes the stop and the measured forces fixed and leaves the field noises independent. Only the forces and duration enter the probability bounds. The realized log scores also use every reported field value in the chosen prefix. No hidden oscillator trajectory is read. The probabilities compare repeated preparations on that path, before conditioning on the particular field readings. An unconditional assertion would need control of the other possible load paths.

| Homes | Seed | Modes | First 8 writes | First 32 | All active writes | Count |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 320 | 1803 | 3, k < 0.5 | 0.011 | 0.048 | 0.091 | 65 |
| 1,280 | 1804 | 8, k < 0.25 | 0.009 | 0.033 | 0.199 | 220 |
| 1,280 | 2804 | 8, k < 0.25 | 0.009 | 0.033 | 0.094 | 98 |
| 1,280 | 3804 | 8, k < 0.25 | 0.009 | 0.033 | 0.156 | 167 |
| 1,280 | 1804 | 27, k < 1 | 0.090 | 0.311 | 1 | 220 |
| 1,280 | 2804 | 27, k < 1 | 0.091 | 0.321 | 0.960 | 98 |
| 1,280 | 3804 | 27, k < 1 | 0.090 | 0.317 | 1 | 167 |

Values are rounded upward. The 20- and 80-home preparations have no positive mode below one. All specified cuts and prefix lengths with data are in the files. Pooling all three large preparations as conditionally independent, add the corresponding divergences before applying the two square roots below. The bound for any joint decision on the first eight modes through 32 passes is 0.056. Conditioning further on a rare selected outcome can amplify errors.

### Did an alternative make different predictions?

The frozen control keeps the same random initial quadratures, measured forces, detector noises and recoils, with both free shears zero. The table gives natural log likelihood ratios of the repair law over each comparator on the actual first eight modes and first 32 writes. The wave score uses the twice-refined numerical frequencies. The probability bounds above also allow for the remaining frequency uncertainty.

| Seed | Over wave | Over frozen | Repair innovation square, 768 degrees of freedom |
| ---: | ---: | ---: | ---: |
| 1804 | 0.027 | 39.45 | 844.01 |
| 2804 | −0.015 | 17.78 | 765.76 |
| 3804 | 0.065 | 26.75 | 764.82 |

The first innovation square is high, with upper-tail probability 0.029 under the calibrated Gaussian model. The short comparison on 2804 at eight writes slightly favors frozen over repair. On all 27 modes through the full 3804 history the observed log ratio is **10.82 in favor of repair over the wave approximation**. There is no uniform fit over all histories or all detectors. These are exploratory comparisons on data already inspected. The direct check tests distinguishability, with no free fit of speed or initial variance.

## Which continuous field?

Use the [equilateral surface and rank pairing](INTERPRETATION.md#effective-field-used-for-prediction) of the forecasts, including its cone points. The nonnegative Laplacian is defined by the integral of squared gradient on the glued surface. For Laplacian eigenvalue λ set w = √(3λ/2) and h = 1/3. Between interventions the effective scalar obeys the ordinary wave equation at speed √(3/2)h edge units per source write. Keep the observed low modes as a spectral readout, associating them in order to the corresponding continuum modes. The detector normalization √k and the transfer from the measured loads are supplied. This comparison tests propagation with that spectral dictionary. It does not bound the errors of replacing spatially localized detectors by continuum point values.

At each step use the following three shears and the same noise model on both sides. The Gaussian opening has independent variance 1.5. Write s = 1/[3(level+1)]. All noises are independent, with the listed variances.

    report √k x        + noise(1/s)
    p ← p + a x + measured force + noise(sk/4)
    report p           + noise(1/(2s))
    x ← x + b p + noise(s/2)
    report √k x        + noise(1/s)
    p ← p + a x + noise(sk/4)

For repair use a = −hk/2, b = h. For the wave use a = −w tan(hw/2), b = sin(hw)/w. With the sources and noises removed, the latter product maps (x,p) to (cos(hw)x + sin(hw)p/w, −w sin(hw)x + cos(hw)p) exactly. The intermediate rate is in split units. For a free wave the physical midpoint derivative in h units is this rate times cos(hw/2). The score uses the split detector above throughout. The earlier regression's midpoint velocity has a different calibration. The exact rotation here describes the homogeneous motion. The indicated injections, noise and observation slots are still apparatus assumptions.

## From the probability law to an error for every decision

Call the conditional repair law P and a comparator Q. In each mode, run the two Gaussian predictors on the same earlier reports. At a reading let their predicted means differ by δ, with innovation variances S and U. If e is the observed innovation under P, the log density ratio increment is

    [log(U/S) + (e+δ)²/U − e²/S] / 2.

Under P the new innovation is independent of the past. Its expected increment is [log(U/S) + (S+Eδ²)/U − 1]/2. Track the mean and covariance of the pair (P predictor, P predictor minus Q predictor). With measurement row f and gains K and L, the first predictor adds K e. The difference d becomes d − L f d + (K−L)e. Between readings apply the two shears and their common recorded force. This gives Eδ² without seeing a private state. Sum the expectations to obtain relative entropy D(P‖Q) and separately sum the observed increments. Tests compare the recursion with directly assembled joint covariance matrices at every prefix of a small experiment.

For any event, grouping the outcomes into the event and its complement can only lower relative entropy by the log-sum inequality. Binary relative entropy as a function of its first probability has second derivative at least four and minimum zero at equality. Thus the probability difference is at most √(D/2). Integration over thresholds gives the same bound for any score in [0,1]. This includes decisions that stop early using the recorded data. It does not cover a different intervention that changes the law, unbounded losses, or extra readings outside the band.

### Allowing for the true continuum frequencies

The [variational calculation](SURFACE.md) brackets each ordered eigenvalue on the intrinsic surface. Use the midpoint of the resulting **frequency** interval for Q. Let Q′ be any continuum model in those intervals. To bound D(Q‖Q′), include the noisy quadratures after each individual shear in a mathematical comparison. Given this larger history, the detector kernels agree. The Gaussian transition costs for the two kicks are bounded by (Δa)² E[x²]/(2sk/4) each, evaluated at their respective inputs. For the drift the bound is (Δb)² E[p²]/s. The deviations Δa and Δb are the largest differences from the midpoint shear at the interval endpoints, by monotonicity here. Propagate ordinary means and covariances from the specified preparation under Q, without conditioning on the field outcomes. The observed forces enter once at the opening kick. Marginalizing the auxiliary variables can only reduce the cost. Call its upper bound B.

Use √(D(P‖Q)/2) + √(B/2), by the triangle inequality for event probabilities. Also apply the same enlarged calculation directly from P to the bracket and take the smaller bound, capped at one. This calculation uses the classical Gaussian representation of this measurement menu. Inferring a quantum interpretation requires the [additional ordering assumptions](FIELD.md#what-identifies-the-ordering). Neither identification of proper time nor an observer at a nonzero depth is a consequence.

Run `python -B -m model.candidate_laws.unison.record_law` then `python -B -m model.candidate_laws.unison.enclosure` from the repository root.

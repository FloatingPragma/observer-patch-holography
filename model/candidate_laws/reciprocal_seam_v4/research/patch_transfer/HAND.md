# Can an observer count the slow directions without the port names?

**2a · PATCH-06.** Yes on the booked one-stock hand. Twelve anonymous positions and a calibrated phase reference resolve a three-dimensional slow subspace. Predictions for 288 held sharp port probabilities miss by at most .000033. Reversing the sign of the generator leaves the sharp probabilities unchanged and misses a coherent reading by .494.

[Counts](hand.json) · [Instrument and inverse](hand.py) · [Independent checks](test_hand.py) · [Registered clock](../../booked_hand.py) · [Separate archive replay](../../FOUNDATIONS.md#clock)

Use the hand of Level 1 owner 5, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. This is a simulated follow-up. The archive contains the restricted port-zero observations. Here we supply all twelve terminal counters, coherent launches and a one-pulse exposure of π/6. Every trial ends with one local result. No claim about the measured population of a primary repair or the dimensionality of propagating fields follows.

## Which information fixes the answer?

Give the reader an unknown unweighted simple graph with maximum degree five, the uniform positive hand H = L/2, and a common pulse. Hide the incidence, all spatial information and the port names. Use u, the normalized constant vector. For each anonymous port j let v be the normalized part of its sharp launch orthogonal to u. Launch (u ± v)/√2 and (u ± i v)/√2 separately. At each counter the real contrast minus i times the imaginary contrast is 2(Uv)/√12, with U the one-pulse evolution. Since Uu = u, adding back the uniform projection recovers the sharp column. The uniform vector fixes the reference phase.

Each row has 2²⁹ aggregate simulated trials. The simultaneous Hoeffding radius over 576 calibration and 288 verification probabilities is below .000117 with risk .001. The reader rounds a matrix logarithm to propose the candidate. A different argument checks uniqueness. For any two allowed generators A,B, both spectra are in [0,5]. In their two respective eigenbases the entries of the difference of generators and of the difference of exponentials are eigenvalue differences and phase differences times the same overlaps. The arc spans at most 5π/6. Thus

    ‖A−B‖F ≤ 5/(2 sin(5π/12)) ‖exp(−iπA/6)−exp(−iπB/6)‖F.

The measured matrix has Frobenius radius .006549. The candidate residual is below .000437. Any other consistent generator must be within .01808 of this one, whereas different allowed generators differ somewhere by at least .5. More general unknown generators and phase standards need fresh tests.

## Held readings

Exact arithmetic on the recovered integer matrix 2H gives first positive frequency (5−√5)/2 and projector P of trace three with every diagonal 1/4. Its unit-diagonal Gram 4P has three nonzero singular values equal to four. Every rank-two approximation loses at least four in Frobenius norm. A reader based on graph distances recovers the same Gram. Sharp launches at two and three pulses test frequencies without contributing to the inverse. At the end reveal the local zero-port label. The inferred bright direction then predicts both quadratures at owner 5’s booked exposures 98 and 182. These are probabilities, distinct from the four archived bits.

From the repository root run `.venv/bin/python -m model.candidate_laws.reciprocal_seam_v4.research.patch_transfer.hand` and compare the output with the counts. Run `.venv/bin/python -m pytest -q model/candidate_laws/reciprocal_seam_v4/research/patch_transfer` for the independent checks.

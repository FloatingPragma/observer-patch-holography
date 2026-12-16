# Does changing one receiver change the apparent order of arrival?

**Yes. On the same four homes the signed timing comparison goes from −1 to +1 when K changes the receiving face.** Even giving each endpoint an unknown delay leaves a discrepancy. K needs at least three independent input histories in a stationary linear description of the three tested face returns. This counts channels in an instrument. It measures no spatial dimension by itself.

[Matched measurements](eleven_faces.json) · [Extraction](eleven_faces.py) · [Calculation](aperture_rank.py) · [Timing and rank](aperture_rank.json) · [Checks](test_aperture_rank.py)

## 2a · Match by observer and appointment

Use the eleven-home material order GABCDEHJKLF. These are simulated follow-ups to sharp shot zero of release 20261203-electric-seams-v1, seed 2026120202. The [extract](eleven_faces.json) retains both run names and manifest digests, absolute home IDs, the list of local faces, areas, oriented boundary darts and the first four return matrices. It also carries two sums over all 210 appointments. Both cuts reproduce the identical 210×15×15 array, SHA-256 `a68fe59588b1f49bca86951d493f7b395245746ac4fcdb3cbff07bf746b35599`. Treat this as one comparison on the common registration.

| Home | Absolute ID | Incident face indices | Material (s,z) |
|---|---:|---|---|
| J | 1597177432 | 6,5,11 | 1,1 |
| L | 1597177738 | 13,7,8 | 4,1 |
| K | 1597177787 | 7,12,3 | 2,1 |
| F | 1597177414 | 9,6,10 | 5,1 |

On fresh copies apply the signed face pilot, keep the matter fixed and read the area-normalized primitive at the receiver. The first record (index j=0, U₀ in the rail comparison) is the identity matrix on the incident faces. Each subsequent record takes one matched free field write, with the [registered recurrence](shear_face.md). No material return or observer-independent scheduler tick enters. A nonzero first record here means an overlapping aperture. These are linear response calculations with supplied excitation, alignment and readout.

For each end select one incident face, held fixed across that comparison. Record the first coefficient of magnitude above .0012 on each of JF,LK,JK,LF. In the four-distinct cases the true first coefficients are at least .0024249 and every earlier coefficient vanishes. Pointwise errors strictly below .0012 preserve this classification.

## 2b · A comparison with no fitted endpoint delays

Take Δ=JF+LK−JK−LF in the reported dates. If t(i,j)=aᵢ+bⱼ+d(i,j)/v, the sending and receiving offsets cancel, even if they depend on the selected local face. The [candidate material coordinates](equal_arms.md) give length contrast +.3359780. The value should retain its sign at every positive common speed. Every home-only distance model predicts the same Δ across settings for one clock conversion.

| Faces at J,L,K,F | Four replies | Δ | If each date is the upper edge of a unit bin |
|---|---|---:|---|
| 5,8,7,10 | 3,2,3,3 | −1 | [−3,1] |
| 5,8,3,10 | 3,3,2,3 | +1 | [−1,3] |
| 11,13,12,10 | 3,2,4,4 | −3 | [−5,−1] |
| 5,8,3,9 | 3,3,2,2 | +2 | [0,4] |

The last two intervals are disjoint. Of all 64 selections with four distinct faces, 40 give negative Δ, 17 zero and 7 positive. Pooling each home's three incident darts with reciprocal square-root area weights gives (1,1,2,2). JF and LK then overlap at launch. The [two filtered comparisons](registered_ratio.md) also test the response shape without using a first-hit clock.

## 2b · Can one local history followed by different filters explain the result?

Use senders J,L,F on 5,13,6. K uses 7,3,12 on matched copies. Let U(z) sum the returned matrices with powers starting at zero. Rows index launch and columns index reception. A description with d intermediate scalar records and arbitrary causal time-independent linear filters before and after gives a product of 3×d and d×3 series. Its determinant must vanish identically for d<3.

The constant coefficient is zero. The next matrix is

    1/9 × [[0,1,0], [1/√2,0,1/2], [√2,1/√2,0]].

Thus the coefficient of z³ in det U is √2/1458. Higher lags cannot change it. At per-entry errors of .0012 on the first four matrices the same coefficient changes by less than .000467. The test sums ε(|xy|+|xz|+|yz|)+ε²(|x|+|y|+|z|)+ε³ over the 60 signed products xyz from the six permutations and the ten ordered triples of nonnegative exponents summing to three. This proves the lower bound. An observed full-rank matrix at one lag **without** the zero condition would not suffice. The [counterexample](test_aperture_rank.py) multiplies two rectangular filters and obtains a full-rank second block with zero third determinant coefficient.

As a check tolerating leakage at the first stop, the 210-term sums at z=.5 and .75 have smallest singular values .11016 and .26085. At .5 a uniform entry error ε per coefficient costs at most 6ε in operator norm. The tail from the free recurrence is at most three times Σ_{j≥210}(j+1)2⁻ʲ by the [same spectral bound](registered_ratio.md). Even ε=.0012 leaves the discounted sum invertible at .5 under that tail bound. The statement concerns transfer between these extended apertures. A field sampled at separate points of one home or a direction-sensitive detector can supply several inputs.

**Implication for OW-27.** The material calibration and the [first signed face reading](rail_match.md) can agree while delays fail the home-only assignment. Preserve the full apertures, match the source event and identify the local clock before inferring a physical range or a deflected bearing. These comparisons keep the matter fixed. The [source-dependent light test](../consensus/cone_shear.md) is separate.

Reproduce from RER with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.aperture_rank`. For an independent extraction pass the acquisition directory containing `acquisition.json`, `small.npy` and `large.npy`, then the original `rail_signals.json` to the `eleven_faces` module. The tests need only the committed extract.

# One local sender and two independent receivers

**Three real readings at 288 predict both quadratures of the first signal at 480.** A different preparation with identical single-site colours and adjacent odd rates fails this prediction. The extra comparison is sensitive to correlations missed by those rates.

[Recorded probabilities](local_contrast.json) · [Replay](local_contrast.py) · [Exact transfer and controls](test_local_contrast.py) · [Earlier local calibration](local_wave.md) · [Changing the background colour axes](../row_26/short_echo.md#a-control-against-a-false-delay)

## 2a · Which records enter the prediction

Use the [six holders](../row_26/six_radii.md) 288–291–290–481–483–480, numbered from 0. These are simulated follow-ups on release `20261203-electric-seams-v1`, Level 4 seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the exterior and equal charges. On the unmodified priority schedule A serves 12,34 and B serves 01,23,45. Each observer counts continuing records including waits.

Start with I/729 + t(ρ−Π/6), t=1/128. Here Π projects onto the six words with one colour 2 among five of colour 1. Use the dephased, outer, middle, inner and even inner launches for ρ. Supply matched trials, a fixed common colour basis and a local reset. At release only 290 replaces its colour by (|1⟩ + s|2⟩)/√2 with independently chosen sign s=±1. The reset consumes its prior correlations. Release through ABAB without intervening measurement. On fresh copies at each stop 288 or 480 measures the X or Y quadrature. Use the two rays (|1⟩ ± z|2⟩)/√2 with z=1 for X and i for Y. Assign them scores ±1 and colour 3 score zero.

For each quadrature let P(s,r) count the indicated detector result r per trial with launch s. Keep every trial. The receiver uses its own answers and later compares launch labels with 290. No reply or selection from the other holders enters

    C = Cₓ + i Cᵧ,
    C_axis = [P(+,+) − P(+,−) − P(−,+) + P(−,−)]/2.

This is the unconditional contrast. The [six-way comparison](local_wave.md) against the all-1 record isolates a different observable. The receipt stores hits indexed by launch sign (+,−), count (1…4), receiver (288,480), axis (X,Y), detector sign (+,−). Divide integers by `units_per_one`. The third outcome completes each probability row.

**First arrival.** The dephased contrasts at 288 are 0, 1/4, 1/4, 9/16. At 480 they are 0, 0, 0, 1/16. The 288 result cannot respond at count one because 01 waits. The first route toward 480 must use 23,34,45 at counts two, three and four. The tests check the early nulls on every launch.

Subtract the dephased reading at the corresponding receiver and count. Call the real change at 288 at count two a and the complex change at count four b+ic. **Predict the change at 480 at count four without using its source-arm replies.** The comparison is

    real       −3a/8 − 3(b+c)/4
    imaginary  −7a/24 + 7b/12 + c/4.

| Preparation | a | b | c | Predicted at 480 | Measured at 480 |
|---|---:|---:|---:|---:|---:|
| Outer | 8 | 1 | −9 | 3−4i | 3−4i |
| Middle | 0 | −6 | 2 | 3−3i | 3−3i |
| Inner | 0 | −6 | 6 | −2i | −2i |
| Even inner | 0 | 6 | −6 | 2i | 2i |
| Diluted three-marker control | −16/3 | 8 | 8 | −10+74i/9 | −12+16i |

Every table entry is in units of **1/24576**. The control uses the [same D as the held-end experiment](../row_26/mechanical_wall.md), keeping all contacts active here. Mix the three-marker vector with weight 1/3 and 111111 with weight 2/3. Its single-site colour laws and adjacent odd rates before the reset match even inner exactly. Joint colour laws can differ. The residual (−2+70i/9)/24576 rejects extension to this preparation.

## 1 · Why three numbers suffice on the stated family

Let o,m,r be changes of the odd probabilities on 01,12,23 from dephased, **before** multiplying by t. They also give the negatives of the three off-diagonal entries classified by distance on the preparation list 0,1,3,5,4,2. Discarding the old colour at 290 deletes its row and column in the difference. The remaining five columns propagate independently for each launched sign. Counts conserve colour populations. On the surviving one-marker words the sign reversal therefore reverses the receiver coherence. The [dyadic calculation](test_local_contrast.py) contracts the two output blocks at receiver colours 1 and 2 against each of the three distance matrices. It gives

    (16/t) (a,b,c) = (8o, o−6m−3r, −9o+2m+3r),
    (16/t) ΔC₄₈₀ = 3(o+m) − i(4o+3m+r).

The first matrix has determinant −96. Elimination gives the prediction above without fitting a gain. Three real linear readings are necessary to reconstruct all three independent source directions. With these two receivers and this terminal protocol, no earlier stop separates the middle and inner changes.

**Resolution.** With absolute error ε on each P, each contrast costs at most 2ε per component. Each change costs at most 4ε. The real and imaginary residuals therefore cost at most 11.5ε and 8.5ε respectively. At ε=10⁻⁶ both control residuals resolve, assuming exact settings. No finite sample precision is claimed.

## 2b · What changes in the shared account

The sign first affects the two receivers at the same respective counts on all five original launches. The later quadrature changes show that a local signal carries information about the preparation. A phase of this colour response can change through the ordered exchanges on a fixed guide. No shift of flight duration, refraction or area follows from these measurements alone.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.local_contrast"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_local_contrast"
~~~

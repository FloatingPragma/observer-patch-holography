# One separate C reading fixes the bright phases

**At the reference GH setting, C can distinguish two calibrations that agree on every pooled CD sign.** A single additional mean on a chosen launch fixes both relative phases and relative gains on the three modes seen by CD. This predicts the independently read change under a GH variation.

[Calculation](phase_lock.py) · [Launch and signs](phase_lock.json) · [Checks](test_phase_lock.py) · [Pooled response](exchange_form.md) · [One-setting meter](angular_meter.py)

## 2a · The comparisons

Use the same Level 202 nine-holder registration, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are prepared v4 follow-ups. At cut 12 compare signed colour means including zero outcomes. Set p=1/3. For the five input amplitudes ABCDF write K for the CD form, C for the single receiver form and H for the CD derivative in p. The [integer reconstruction](exchange_form.py) supplies these matrices. Assume one invertible complex-linear preparation map T fixed across both arms, launches and GH settings. Normalize each arm to unit total input after T. Keep the calibrated relative phase of the two arms. CD and C signs are absolute means in these units.

1. Prepare each of K's five orthonormal eigenmodes with the same vector in both arms. Require the CD means to be the three positive eigenvalues .77519627, .23813250, .05958790 and twice zero. Check the three bright pairs for zero complex overlap by the all-holder signs at relative phases 0 and π/2.
2. The first maximum fixes the highest mode by equality in the Rayleigh bound. Orthogonality then fixes the second and third by the same argument on the remaining subspaces. Each bright column has an unknown complex multiplier. The zero readings confine both other columns to the dark kernel.
3. For the sixth launch put the top unit eigenvector v of **C alone** into both arms. Require C's mean to equal its largest eigenvalue .2744850061. This fixes Tv parallel to v. The squared overlaps of v with the three bright modes, in ascending order, are .00923012, .27657901, .71419087. All three multipliers must therefore coincide.

The calculation isolates the roots of the exact rational characteristic polynomials and encloses the spectral projectors by interval arithmetic. Each of K, C and K−C is positive semidefinite of rank three, so all have the same support. The overlaps are traces of products of rank-one projectors. H kills the dark kernel. In particular a unitary commuting with both K and C is scalar on the bright subspace and arbitrary on the dark one. For general T the dark block remains free. It can affect absolute responses of mixed bright and dark launches through their total normalization. It cancels from normalized CD angles and from the separately normalized, entirely bright meter arms.

## A control and a held prediction

Flip just the highest bright phase by π. The five calibration launches pass. All pooled reference CD signs agree even on arbitrary coherent pairs because this flip is unitary and preserves K. The separate C reading resolves the difference.

| Calibration | Sixth C | Sixth D | Sixth CD | Meter CD at p=1/6 | Meter CD at p=1/2 | Inferred slope |
|---|---:|---:|---:|---:|---:|---:|
| Unchanged | .27448501 | .34556555 | .62005055 | .00226517 | .01386992 | .08200840 |
| Phase flip | .10462228 | .51542828 | .62005055 | .00107616 | .01505893 | .09835819 |

This proves minimality of one **extra separate mean** after the five checks against the ambiguity left by all-holder and pooled CD reference data. A mean requires repeated trials. The slope conversion uses the known trace −33/256 of H. The two endpoint signs are held out of the reference comparison. The source dial, launch vectors, fixed map assumption and linear colour propagation are supplied.

**Resolution.** Suppose the first five checks are exact and C's sixth deficit below the maximum is at most δ. The top gap exceeds .199. For y=Tv/‖Tv‖ and α=v†y the orthogonal residual has square at most δ/.199. Divide the bright block of T by α‖Tv‖. Every diagonal multiplier now differs from one by at most

    e = √[δ / (.0092 (.199−δ))].

Hence any normalized bright launch differs up to the same phase by at most 2e. The two-arm slope reading changes by at most 4e times the meter's eigenvalue spread times ‖H‖, with ‖H‖ ≤ 33/256. For δ=10⁻⁸ this is below .00277. This bounds the meter reading only, with fixed trace and no other errors. It does not propagate uncertainties in the first five calibrations, fitted inputs or endpoint sign means.

## 2b · Physical comparison still needed

This fixes the [angular response](angular_ranges.md) within the preparation class. A physical area inference requires a separate length observation that agrees on the same launches and varies with the same source. A discriminating test would hold the reference length conversion fixed and compare a second, independently timed or surveyed boundary under the two GH changes. Whether this response describes proper area at fixed volume remains open.

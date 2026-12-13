# Can the electric moment restore the neutral transport law?

**No additive correction from the charge and link readings alone works for both colour signs.** For the same sharp launch at positions 47–50 in [guide order](parity.md#actual-matched-counts), the difference between two sign-moment defects is exactly twice a measured crossing probability minus one. The entire distribution of signed electric readings agrees between the launches.

[Derivation from the records](moment.py) · [Receipt](moment.json) · [Integer matrix check](test_moment.py) · [Neutral prediction](../transfer/shell.md)

## What must agree

Use the same calibrated signs and matched first layer as in the [parity comparison](parity.md). Write Q = R+L, J = R−L and M = QX, with X relative to guide index 48.5. The neutral identities predict zero for all three defects

    Q′−Q,   J′−J,   M′−M−J.

Allow arbitrary additions to Q, J and M from the sharp charge and electric readings, including weighted sums of link squares and their first moments. Even the coefficients and weights can depend on address and count. Require the same prescription on the two launches. By [first-sweep insensitivity](parity.md#why-the-first-sweep-is-insensitive) every such correction agrees between signs at both stops. Taking the symmetric minus alternating contrast therefore removes every added term. This also covers nonlinear functions of the terminal electric distributions used as additive terms. Changing X inside QX can introduce mixed terms outside this class. A joint phase and electric instrument or a sign-dependent coefficient would also require another test.

## An exact two-launch contrast

Put the lower at 48. The first layer acts at 46, 48 and 50. Write l,m,r as bits indicating a left outward move, a middle exchange and a right outward move. The two outer pairs each pay a squared-link increment of 1. The middle increment is zero. With g = π/4, set

    d = 1/216,     w = √(g²+d²),     s = sin(w)/w,
    u = (cos w + i d s, i g s),     v = (1,i)/√2.

The eight outgoing amplitudes are u[l] v[m] u[r] up to a common phase. No positive pair meets during this matching. The two colour signs now differ solely in how a later exchange comparison acts on these alternatives. Put p = |u[1]|² and y = Im(conj(u[0]) u[1]). A terminal holder at 46 reads occupancy with probability p.

For completeness the following entries are the differences of the three outgoing comparison matrices on the eight alternatives. The column flips the specified bit from 0 to 1 relative to the row. The reverse entry is the complex conjugate. All omitted entries vanish.

| Entry | Q | J | M |
|---|---:|---:|---:|
| Diagonal | −6+2l+2r | −2+2l+4m−2r | −3−l+6m+r |
| Flip m | 2i(l−r) | i(−4+2l+2r) | i(2−l−r) |
| Flip r when m=0 | 2i | 2i | 3i |
| Flip l when m=1 | 2i | −2i | −3i |

To obtain each entry, expand [the local density](../../research/tie_price/README.md#the-comparison) in permutations of the triple, including the induced electric writes. Apply each permutation to an ascending assignment of the positive names. Within its output charge pattern an even reordering contributes zero to the contrast and an odd reordering contributes twice the coefficient. The [test](test_moment.py) checks every entry with integer real and imaginary parts after doubling M.

Contracting the table with the product amplitudes yields final contrasts (−6+4p−4y, 4−4p, −2+2p). The initial contrasts are (−6, 2, −3). Hence the three **defect contrasts** are

    4(p−y),    2−4p,    2p−1.

The last value is strictly negative since sin(w)/w decreases for 0 < w < π and w > g, giving p < sin²(g) = 1/2. At least one corrected moment defect has magnitude at least 1/2−p. At zero electric difference the contrast vanishes.

## Held comparison and scope

The measured crossing probability in this calculation is .4999962716653. The moment defect contrast is −.0000074566694. Moving the lower to 49 by reflection keeps the total contrast and reverses both signed contrasts. The [replay](moment.json) agrees on the reflected launch. With the lower at 47 the moment contrast is +.00004466304 and reflection again reverses it. Absolute errors below .000003 per reconstructed moment defect resolve the interior contrast. The numerical tolerances in the tests describe calculation precision only.

This rules out a common additive electric repair of this sign transport law on the named releases. The collective charge comparisons, the registered dynamics and the neutral proof stand. No universal obstruction to other transport laws follows, and no binding or rest energy is inferred.

Run from the RER root.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.charged_bound
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "$m.moment"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_moment"
~~~

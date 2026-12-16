# How much price variation could the two modes hide?

**2a · Four probabilities per charged channel suffice on a short branch.** With absolute probability errors ≤10⁻⁵ around the [prepared returns](transfer_scale.json), the odd and even electric coefficients differ by less than **0.249%** of the even coefficient. This bound allows different stationary waiting phases and different exchange strengths.

[Interval check](price_bound.py) · [Bounds](price_bound.json) · [Replay and controls](test_price_bound.py)

Use the [four registered holders and charged stocks](transfer_scale.md) on Level 202 r3000, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups. On fresh copies in each reflection parity σ prepare (O+I)/√2 or O, where O=(A+σD)/√2, I=(B+σC)/√2 include their matching fields. A and D count continuing records including waits. Ask whether either end holds the lower after two or four writes, without an intermediate reading. Keep all attempts.

## Eliminate the delay

Suppose each channel repeats its own lossless two-order period from [the transfer test](transfer_scale.md), with g>0, D=4χ, w²=g²+D², (Y,Z)=(g,D) sin(w)/w. Let R be its Bloch rotation, e the outer pole, a=R⁻¹e and b=R⁻²e. Twice the two end rates minus one give (aₓ,a_z) and then (bₓ,b_z). For rotation angle Θ, Cayley–Hamilton gives

    Re = (1+2 cos Θ)(e−a)+b.
    (Re)ₓ = bₓ + aₓ (b_z−a_z)/(1−a_z) = −2YZ.

The z component used e·Re = a_z. In the registered factorization the diagonal delay acts first and leaves e fixed. Thus

    Y = √((1−a_z)/2),     Z = −(Re)ₓ/(2Y),
    s = √(Y²+Z²),         χ = Z asin(s)/(4s)   for 0<w<π/2.

The interval calculation uses the recorded rates with 160-bit ball arithmetic. The two bounds use different inversions and need not be tight.

| Inputs per stop | Assumed branch | Absolute difference below | Relative difference below |
| --- | --- | ---: | ---: |
| Two real inputs | 0<w<π/2 | .00002300 | .00249 |
| Add (O+iI)/√2 | 0<w<π | .00002486 | .00269 |

In the second line the y readings restore the sign of cos w by the complex transverse formula in [transfer_scale](transfer_scale.md#sign-and-held-change). The branch matters. Scaling both g and χ by (π−w)/w and reversing the delay changes the period to minus its complex conjugate. **All real-input end rates agree at every stop.** The additional input separates the two alternatives. The controls also recover a planted 25% increase with a changed delay.

The sign requires the calibrated relative phase of O and I even on the real inputs. The bounds assume the stated instrument and model with no extra channels. The two neutral beat standards π/2 and 2π/3 radians per period distinguish the channels. Their interpretation as physical momentum transfers is open. Both coefficients agree with 1/108. This limits variation between two fitted contact coefficients, leaving intrinsic running and a lightest-charge onset unmeasured.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.price_bound"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_price_bound"
~~~

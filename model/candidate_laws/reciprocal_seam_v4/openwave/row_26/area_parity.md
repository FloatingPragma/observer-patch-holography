# Can an orientation-independent reading see the hidden change?

**Yes.** Compare two cycle labels from independent copies and count agreement.
Reversing both cycles leaves the comparison unchanged. Its slope on the
[four-stop change](past_price.md) is nonzero. A second launch excludes any
smooth function of this agreement alone as the complete boundary term for
the specified entropy.

[Checks](test_area_parity.py) · [Label frequencies](past_price.json) · [Held launch](moving_source.md)

## 2a · A binary comparison

Use the Level 4 follow-up on 288–291–290–481–483–480 numbered 0…5.
Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
Keep the exterior and equal charges fixed. Use the [survey reference](survey_kernel.md)
and perturbation t from the four-stop preparation. Count continuing records,
including waits. Count 0 has B next. At counts 1 and 2 read either 123
at 290 or 432 at 481.

On two independently prepared copies measure the [three phases](contact_angles.md)
of the cyclic permutation R, using the same order on both. Use R = S₂₃ S₁₂
with B next on 123, its inverse with A next, and the reflected rule on 432.
These are supplied terminal comparisons. The four ordered frequencies
s,l,h,a also give the phase frequencies (s+a,l,h). All outcomes count.
The probability of phase agreement is

    M = (s+a)² + l² + h² = (1+2|⟨R⟩|²)/3.

The second equality follows by the three-point Fourier identity. Inverting
both cycles or conjugating both comparisons interchanges l and h. Write
x = Re ⟨R⟩ and d = −Im ⟨R⟩. The reference gives x ≈ .55897911 and
d ≈ −.19875671.

## 1 · Why a single effect can fail

Write D=i(R−R†)/2. The exact partial traces of the perturbation in
[past_price.py](past_price.py) give the local derivative εD/297.
Here ε is −1 on 123 at count 1 and +1 there at count 2. It has the
opposite sign on 432. Complex conjugation and interchange of the outer
slots each negate D. Any single-copy linear effect invariant under
either symmetry therefore gives zero slope. This statement concerns
the local cycle and does not reverse the physical history.

The reference itself has unequal mixed frequencies. Since tr D²=12,

    x′ = 0,    d′ = ε 4/99,    M′ = (4/3) d d′ ≈ −ε .01070743.

The two arms t=±1/400 differ in agreement probability by more than
.00005353. The central difference is exact because M is quadratic.
Absolute error below .0000267 per rate resolves the sign. As a check,
the [whole-triple swap](bridge_turn.md) on two copies gives purity
with slope 2εd/297 ≈ −ε .00133843. Averaging the reference with its
complex conjugate while keeping the direction fixed kills both slopes.
The control uses a changed reference at the chosen stop.

## 2b · A second comparison on the same reference

Test whether the entire fixed-volume boundary term in nats could be
one differentiable function f(M) at 290, count 1. The 27-label entropy
has slope β δq. For cancellation on the four-stop change this requires

    f′(M₀) = −3β/(4d) ≈ 4.561481.

On the independent moving contrast at that same stop the [four measured
frequency shifts](moving_source.md) give δx=−1/4, δd=1/4 and δq=1/2.
Hence δM=(d−x)/3 ≈ −.25257861. The predicted residual is

    β/2 + f′(M₀) δM ≈ −.547716 nats per unit admixture.

The derivative mismatch exceeds .5477 for that fixed gain. This excludes
the specified one-variable comparison even allowing a free scale.
It places no such bound on a different comparison with additional inputs.
Cycle agreement measures a colour correlation. Physical area, the
fixed-volume operation and ordinary gravitational coupling remain open.

~~~sh
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_area_parity.py
~~~

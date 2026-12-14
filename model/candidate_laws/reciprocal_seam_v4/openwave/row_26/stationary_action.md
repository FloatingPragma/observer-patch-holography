# One visit determines the mean integrated colour phase

**When the preparation is stationary through each matching, 290 and 481 recover the mean unwrapped phase of the [positive sweep action](action_probe.md) on all 729 colour words.** The same three frequencies give both the integrated phase K and the endpoint derivative Q. The two quantities differ even after a constant rescaling.

[Exact certificate](stationary_action.py) · [Readings](stationary_action.json) · [Checks and negative control](test_stationary_action.py) · [One-marker calibration](phase_source.md)

## 2a · Measurements and prediction

Use the [one-visit experiment](one_visit.md) on 288–291–290–481–483–480. Level 4 seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups. Keep the exterior fixed, use three equal-charge colours and subtract the common electric phase. A serves 12 and 34. B serves 01, 23 and 45. Each holder counts continuing records including waits. A then B is one sweep.

Supply equivalent trials, a common random choice of one of four bases and terminal analysers. Record a,b at 290,481 just before A, then c at 290 just after A. Let u,r,h be the frequencies of a=b, a=c, b=c. On **fresh unprobed copies** require separate stationarity through A and B. With o,m,i the absolute odd rates of the outer, middle and central links, the result in radians per sweep is

    ⟨K⟩ = (π/2)(2o+2m+i) = (π/2)(9+2u−8r−8h)
         = (π/4)(⟨Q⟩−6o).

The first equality is proved below. The others follow from [the three frequency identities and pressure balance](one_visit.md). Absolute error ε per frequency gives error at most 9πε on the mean phase, assuming the prescribed settings and stationarity. Sharp starts at 290 and 481 with [the five-layer preparation](central_record.md) give π/3 and π/2. The three-marker control gives π with Q=7. Fresh unprobed active-link repeats check the first expression separately. No single phase frequency is implied for a mixture.

## 1 · Why the winding is fixed

Let C_A,C_B sum the odd projectors on each matching. The layer unitaries are exp(−iπ C/2). The disjoint projectors commute, giving integer spectra in 0…2 and 0…3. Their phases are distinct within each list. Hence a preparation ρ commuting with both layers commutes with C_A and C_B individually.

Use two parameters v,t in [0,1]. Set x=v(1+t)/2 and y=v(1−t)/2. In the [auxiliary double pass](action_probe.md#1--deriving-a-commuting-path) replace its two factors by S+ixI and S−iyI, respectively for positive and negative stagger. Write T for the traced product, c for its common-colour scalar, and D=T/c. At v=1 this is exactly the existing path with interpolation parameter t/2. The certificate verifies in the permutation algebra that

* D(v,0)=I and D(v,1)=W(v)=exp(−iα C_B) exp(−iα C_A), where α=2 atan(v). Before division the endpoint is (3+iv) times the ordered product of the five I+ivS.
* [T,(∂ₓ−∂ᵧ)T]=0, hence [D,∂ₜD]=0.
* T is invertible throughout, including on the common-colour line.

Consider the scalar

    f(v) = Re tr ρ i ∫₀¹ D(v,t)⁻¹ ∂ₜD(v,t) dt.

The inverse bound below makes this real analytic on a neighbourhood of [0,1]. At small v the entire path lies close to identity. The commuting derivative allows termwise differentiation of the log series, so the integral is log W(v). In the trace against ρ its derivative in v equals tr ρ W⁻¹W′ by cyclicity and [ρ,W]=0. Differentiating the two ordered factors now gives f′(v)=α′ tr ρ(C_A+C_B). Since f(0)=0, **f(v)=α tr ρ(C_A+C_B)** near zero and hence on the whole interval by real analyticity.

Only at v=1 use the already verified simultaneous normal diagonalization of the original path. On each eigenline the real part of iD⁻¹∂ₜD is minus the derivative of the continuous phase, exactly the generator after polar normalization. Thus f(1)=⟨K⟩. No commutation with ρ at intermediate t is required. Using a principal logarithm at v=1 instead would lose whole turns. The independent quadrature check on the 90 words of inventory (2,2,2) finds an eigenphase above 2π.

### Exact inverse bound

Expand G=T†T as a polynomial in x,y with 720 permutation coefficients per monomial. The identity coefficient has constant 9 and all its other coefficients are nonnegative. For every other permutation the operator norm is one. Since x+y≤1, each monomial xᵃyᵇ is at most 4⁻ᵐ with m=min(a,b). Sum the absolute real and imaginary coefficients times that bound over all nonidentity terms. The exact result is 5820009/1048576, less than 6. Hence G≥3I. The calculation uses Gaussian integers represented exactly in binary64. The twelve factors give at most 2¹² terms with trace factor at most three. Every product or weighted commutator sum stays below 12(3·2¹²)² in absolute components. The final norm bound uses rational arithmetic.

## 2b · Scope

The [one-marker A-low mode](phase_source.md) is stationary after a sweep only. Its phase differs from π/2 times its sum of active odd rates by more than .01 radians. This control rules out dropping the separate stationarity assumption in general. The extension fixes a mean phase for the chosen interpolation on the equal-charge guide. It leaves the calibration to elapsed physical time, charged motion, and the identification of the score with metric stress open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.stationary_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_stationary_action"
~~~

# Can extra slots repair the angular clock?

**Changing the ruler separately on each sphere does not rescue exact angular scaling in the class below.** This is a calculation on the law. The [measured reversal](README.md) concerns Duet Cycle, the bare control in Duet Watch. The final law remains open.

## 1 · Substrate

Assume a finite linear update on each of two uniform preparations. One operation can use any fixed finite circuit with entries algebraic in a single turn $z=\exp(\mathrm{i}t)$. This includes any fixed number of contacts and idle slots, fixed extra rotations and opposite phases on paired edges. Take two observable beat angles on each preparation. They can come from eigenvalues or ratios of eigenvalues. All four phase factors are algebraic in their respective turns by the characteristic equations. Restrict to continuous branches on an open interval where the first, unpaid beat varies. One can shrink to avoid crossings and stationary points. No two circuits need have the same size.

## 2a · Observer measurements and effective fields

Suppose an observer can match motion across the preparations so that *both* angular readings scale by the same positive irrational factor $\rho$ throughout an interval. Allow separate constant offsets on the two beats. The turn on the second preparation can be any continuous function of the first. Then **the second beat on the first preparation must be affine in the first beat**, with rational slope.

Here is a proof extending the [fixed-turn argument](../../duet_cycle/READINGS.md). Let $u,v$ be the two phase factors on the first preparation. Since $u$ varies, the circuit turn is algebraic over the rational functions of $u$. Indeed, clear denominators in a polynomial relation and read it as an equation for the turn. It has positive degree since $u$ is nonconstant. Consequently $v$ is algebraic over the same field. On the second preparation the corresponding pair also satisfies a nonzero polynomial relation with constant coefficients. Absorb the two constant offsets into the coefficients. Local logarithms on an interior subinterval then give

$$
F(u^\rho,v^\rho)=0.
$$

This identity of analytic functions holds in a neighbourhood by continuation from the interval. Use a square-free irreducible equation of $v$ over $u$. Exclude the zeros of its leading and constant coefficients, its discriminant, its coefficient poles and $u=0$. There are finitely many exceptions. Away from them the roots are finite, simple and nonzero. Continue from an ordinary point along a path to a small circle about zero, around it and back. The roots are permuted. After a positive number $a$ of such loops the initial branch returns. The winding of $u$ is $a$, and the winding of $v$ is an integer $b$.

Now repeat that returning loop $\ell$ times. Each monomial $c_{ij}u^{\rho i}v^{\rho j}$ acquires the factor $\exp(2\pi\mathrm{i}\rho\ell(ai+bj))$. Distinct integer weights $ai+bj$ give distinct factors at $\ell=1$. The Vandermonde system for consecutive $\ell$ starting at zero forces each group of equal weight to vanish on the original neighbourhood.

Choose any nonempty group. A lone monomial cannot vanish. Write $r=\gcd(a,|b|)$. After division by one monomial the group is a nonzero Laurent polynomial in $(u^{b/r}/v^{a/r})^\rho$. Its argument belongs to a finite set and is continuous, hence constant. Taking local phase derivatives gives $a\,d\arg v=b\,d\arg u$. This proves the claim without any regularity assumption on how the two turns are matched beyond the stated branch choice.

## 2b · Shared readings

For the backgrounds in the [experiment](PLAN.md) the ratio of upper ready rates is $e^{-7/32}$. This number is irrational. Otherwise $e^7$ would be rational. To check the latter impossibility let $f_n(x)=x^n(7-x)^n/n!$. All endpoint derivatives are integers by expansion about each endpoint. Repeated integration by parts puts $\int_0^7 e^x f_n(x)\,dx$ in $\mathbb Z+e^7\mathbb Z$. The positive integrals tend to zero by the factorial bound, which a fixed rational denominator forbids.

At rest a positive gap with nonzero quadratic response has zero first derivative and nonzero second derivative with respect to the unpaid beat. It cannot be affine on an interval extending to rest. In Cycle this follows directly from $\cos\omega=\cos\theta-\mathrm{sinc}(\theta)(1-\cos\omega_0)$ for fixed $\theta>0$ and varying unpaid angle $\omega_0$. Thus adding any fixed finite number of slots in the stated class cannot yield both exact common angular scaling and that response. The proof does not require the paid dispersion to be exactly relativistic.

The exclusion concerns continuous bands and an exact irrational conversion. Finite data can test a particular circuit within errors. They cannot establish irrationality. A finite list of settings, a different comparison such as a first difference of a field reading, or an update outside the stated class requires a separate test. No conclusion about all observer clocks follows.

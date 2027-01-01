# A timing test even if the quantum predictor never returns

**Unequal gaps require at least 6 h/T, whatever the dimension.** An independently measured budget below this would exclude every unequal three-gap pattern in the [sharp autonomous model](SPACING.md), even if the hidden state never repeats. The uniform minimum is [5.5 h/T](ENERGY.md). With a state return the [stronger bound](BOUND.md) is 7.5 h/T. The new general lower bound need not be optimal.

This tests the same observer, 65180, on the same bounded Level 202 preparations. It assumes a closed time-independent Hamiltonian bounded below, a fresh copy for each query, a common sharp prediction of the payer and position within an intake, and three repeating positive gaps on A’s own clock. T denotes the proposed duration of twelve of A’s receipts. No energy or elapsed duration was independently measured.

## 2a · From A’s book to a finite set of moments

Let L=T/4. Sort the three gap fractions in units of L as x≤y≤z, with x+y+z=1. Write u=(E−E₀)L/h for energy above ground in the prepared spectral distribution. Put e(r)=exp(2πi r u). The [57 formal lag comparisons](extra_memory.py) on each of the 24 books imply zero expectation for

    e(1), e(2), e(k+g) for g in {x,y,z} and k in {−2,−1,0,1}.

Indeed a gap, its complement in one block, and either of these extended by a block are spans in A’s book. Each span has an equal-duration witness with distinct certain outputs. Pull both supports back by the earlier evolution to get a vanishing overlap, and take complex conjugates for negative durations. This needs neither periodicity of the hidden state nor discrete energies.

For x≤1/6 the [two-sample inequality](ENERGY.md) gives mean u ≥ 1/(4x) ≥ 3/2. For x≥1/6 and unequal gaps, x<z, so the four functions below also have zero expectation.

    d(k) = [e(k+z) − e(k+x)] / [2πi (z−x)]
         = u ∫₀¹ e(k+x+s(z−x)) ds.

Use the integral for evaluation at the corner x=y=z only. At equality there is no zero-mean premise for d(k). This is why the bound does not apply to equal intervals.

## A checked lower bound on the whole distribution

The [certificate](energy_dual.json) covers all shapes by triangles. Each triangle chooses a real linear combination P of the above zero-mean functions’ real and imaginary parts. The [integer checker](energy_dual.py) proves throughout that triangle

    u ≥ 3/2 + P(u)     for every u ≥ 0.

Taking expectations gives the claim since T=4L. A distribution of infinite mean already satisfies the lower bound. Linear programming found the coefficients. Verification needs no solver.

Each list gives coefficients in millionths, first the fourteen real parts of e in the displayed order, then their imaginary parts, then the four real and four imaginary parts of d. Let A and B be the sums of absolute coefficients of the ordinary and divided terms respectively. The check A+20B≤20−3/2 proves the tail u≥20 since |P|≤A+uB.

## Why the finite check covers every shape and every energy

The shape triangle has corners (x,y)=(1/6,1/6), (1/3,1/3), (1/6,5/12). Divide every side into N=64 equal parts and draw the parallels. At each vertex use u=0,1/64,…,20. On each small triangle every gap varies over a width at most H=1/(3N).

* **Shape.** At fixed u the interpolation error between the three vertices is at most (2πu H)²(A+uB)/8. Each exponential depends on a linear combination of the gaps with range at most H, including the convex combination inside the integral. Taylor expand around the weighted mean. The linear terms cancel and a variable in an interval of width H has variance at most H²/4.
* **Energy.** All frequencies in the integral and the ordinary terms have magnitude at most 2. With step h'=1/64, the interpolation error on a segment starting at u is bounded by h'²/8 times ((4π)²[A+(u+h′)B]+8πB) by differentiating twice. The checker reserves this much at both endpoints, with an even larger allowance at the right. The shape allowance is convex in u, so the straight interpolation of its endpoint values also suffices.
* **Integer evaluation.** The code rounds upper errors upwards in millionths, using (2π)²<39.479, (4π)²<157.914 and 8π<25.133. The circle table reduces to the first quadrant and uses the cosine series through degree 20. With S=50,000,000, the integer approximation of 2πS is within one. Argument error is below 2/S. Each positive Taylor term is calculated by two truncated products, costing less than 2/S per recurrence. After the first term, previous errors multiply by at most (π/2)²/12<0.21. Each of ten terms thus costs below 3/S, and the omitted tail is below 1/S. This gives error below one millionth per ordinary component. Distinct vertex fractions differ by at least 1/768. The difference quotient amplifies the two ordinary errors to below 0.000245. Rounding its denominator adds below 0.000001 since |d|≤20. The final integer division adds at most 1/S. At coincident fractions the bound is 20 millionths plus 1/S. The checker reserves 300 millionths per divided component.
* **Size.** All signed integer products fit in 64 bits. The largest possible circle quotient numerator is at most 2(S+50)·768·S, below 3.85×10¹⁸. The coefficient sum and tail check keep each dot product below 2×10¹⁵. The shape allowance numerator is below 1.3×10¹⁸.

Run `python -IB energy_dual.py` with NumPy. The 109 combinations cover 4,096 triangles at 2,145 vertices. The minimum sampled slack after all allowances is 922 millionths.

# How accurate are the three response readings?

These bounds concern the [specified ring and generator](README.md). The [interval check](bound.py) certifies the infinite oscillator at zero phase. The [six-seat calculation](angle.py) is an independent numerical check using probabilities at finite phase. The following accuracy requirements for a detector concern its expected probabilities. The archive contains no sample of these trials.

## Isolate each line

Write H(0) = νN + diag(0,1/24) + J + V, with X the sublattice swap, D the displacement by α, V = −J X(D+D†)/2, H′(0) = iB = −iJ X(D−D†)/2 and H″(0) = −V. At zero phase V preserves number parity and B reverses it. Both have norm at most J. Use J = 1 or ½.

By the variational principle the two eigenvalues for occupation n lie between nν and nν + 2J + 1/24. The intervening gap exceeds 0.45. To distinguish the two lines, split off the n block within its parity. The isolated block has energies

    nν + J + 1/48 ± √((1/48)² + J² Dₙₙ(α)²).

The complementary compression lies in the other occupation bands by the same variational bounds. For n = 0, 1, 2 the check gives Dₙₙ(α) > 0.94. The squared norm of the omitted coupling is

    J² ((1 + Dₙₙ(2α))/2 − Dₙₙ(α)²) < 0.01.

Restoring it moves ordered eigenvalues by at most 0.1. Thus the upper line lies at least 1.94J − 0.1 above nν. Only the lower line can be near the verified trial energy e between nν and nν + 1/8. Its distance from every other line exceeds 0.4.

## Bound the omitted oscillator levels

The real trial vectors v, z in [measure.py](measure.py) use 16 levels per sublattice, with v normalized and z on the opposite parity with norm below one. The exact derivative of the eigenvector is i times the solution of (H−E)z = −Bv for exact data. The response formula is

    C = −⟨v,Vv⟩ + 2⟨Bv,z⟩.

Use 42 decimal digits of interval arithmetic and compute the displacement blocks for a = α, 2α by

    Dₘ₀ = exp(−a²/2) aᵐ / √(m!)
    Dₘₙ = (√m Dₘ₋₁,ₙ₋₁ − a Dₘ,ₙ₋₁) / √n.

At m = 0 drop the first term in the numerator. For a real vector x on the kept levels, unitarity and composition of the full displacements give

    ‖Vx‖² or ‖Bx‖² = J² (‖x‖² ± ⟨x,D(2α)x⟩) / 2.

Subtract the squared norm on the kept levels to bound the entire tail. Add tail norms to each residual by the triangle inequality. With ε = 10⁻⁹ both ‖(H−e)v‖ and ‖(H−e)z+Bv‖ are below ε. The reported response differs from the trial formula by less than ε.

The spectral theorem bounds the energy error by ε and the normalized vector error after choice of sign by √2 ε/0.4 < 5ε. Inverting on the opposite parity bounds the z error by (ε + ε + 5ε)/0.4 = 17.5ε. The response error is under (1 + 10 + 2(5 + 17.5))ε = 56ε. Allow 10⁻⁷ per response. Including rounding, the exchange and electric errors are under 11ε and ε respectively. Obtain the oscillator contribution by subtraction. Allow 2×10⁻⁸ for each component and 8×10⁻⁸ for its second difference. Even the smallest negative second difference keeps its sign.

## Compare with a detector at finite phase

At complex |q| ≤ 0.15, the perturbation has norm at most J(exp(0.15)−1) < 0.2. A contour of radius 0.2 around the isolated line therefore retains one simple eigenvalue. For real q, conjugation reverses the phase, so the analytic energy is even. Cauchy's bound on the coefficient of qᵐ in E(q)−E(0) is 0.2/0.15ᵐ.

Combine J(p(+q)−p(−q))/q at q = 0.002, 0.004, 0.006 with weights w = (3/2, −3/5, 1/10). These secants of the current cancel the quadratic and quartic errors. With x = q/0.15 the remaining absolute error is bounded by

    (0.2/0.15²) ∑ |w| x⁶ (8/(1−x²) + 2x²/(1−x²)²) < 4.6×10⁻⁸.

Even allowing 5×10⁻⁹ error in each probability adds at most 2J ∑ |w| (5×10⁻⁹)/q, keeping the total below 10⁻⁵. This is a resolution target. The zero-phase exclusion follows independently from the residuals above. Neither calculation establishes mechanical impulse calibration or identifies which energy travels with the charge.

# Why the unknown radiation cancels

Use the [same Level 1 geometry and clock correspondence](README.md) from `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The [electric readings](../../row_04/charge_release/electric_count/PROOF.md) determine the free frequencies and constrain the common positive scale. The [signed charges and price comparison](../price_spectrum/PROOF.md) determine the reverse signal. Here the two ensembles can have different radiative inputs.

## Construction and data

Prepare the strict double at 1 and vacancy at 3. Put sharp lowers at 10 and 25, visitor q at 56, and the same balancing colours as on the corresponding price bank. Every remaining owner including 52 has a neutral upper. Count both coins of the strict opening. The inverse projects onto that entire opening column. Store the two blank probabilities at analyzer phases 0 and π/2, on fresh copies, multiplied by 10¹². For each n in `ages` the two entries in `blanks` use no visit and a first-record visit respectively. Their detector wait is n+1. The [generator](acquire.py) composes the two pieces of free evolution as products of coherent displacements, including the electrostatic background and the symplectic phase. The registered bank uses the prescribed ground. The extra mixture uses amplitudes vⱼ = 0.7 exp(ij) and −vⱼ/2 in oscillator units with probabilities 0.4 and 0.6, plus a constant phase on the visit. This is a sensitivity test.

The [reader](read.py) takes Z = (2p₀−1) + i(2p₉₀−1). Its argument uses the moved arm in the bra. Matched copies at a given appointment must start with the same incident field, sharp charges and coherences. The visitor's decision is independent of them. No hidden monitor keeps a path copy. The two phase settings share their phase reference.

## Exact operator identity

Let U be one free step. Let Tₓ be the dressed translation by a permitted current x, with the material permutation understood. Take a = 3 on the source seam and b = q on the visitor seam, zero elsewhere. They have disjoint supports and commute. Write E(k) = U⁻ᵏ E Uᵏ and define the linear response Pₖ by

~~~text
Tₓ† E(k) Tₓ = E(k) + Pₖ x .
~~~

Here P₀ = I. From the [registered step](../../../SPEC.md#electric-seams), P₁ = I − L with L = h² C A⁻¹ Cᵀ, and Pₖ₊₁ = (2I−L)Pₖ − Pₖ₋₁. Every Pₖ is symmetric. Reciprocity is thus a consequence of the tested dynamics. No occupation enters.

A visitor that returns after one step changes U into U Dᵦ where Dᵦ = U† Tᵦ† U Tᵦ. On each sharp divergence sector the electric step gives

~~~text
Dₓ = exp[−i σ (x·E + x·x/2)]
~~~

up to a sector phase. Indeed T translates E at fixed face flux. The face factor commutes with T, leaving the difference of electric squares. Any extra phase depending only on the divergence is a scalar on the named sector. A linear term in the electric factor adds a constant. This argument uses the radiative Weyl translation convention and the c4 electric response on that space. No phase is inferred from a bridge. A new sector-dependent response to transverse readings would require a different proof.

The unvisited arm overlap at wait m is the expectation of

~~~text
Oₘ = (Tₐ† Uᵐ Tₐ)† Uᵐ = Dₐ(0)† Dₐ(1)† ... Dₐ(m−1)†,
Dₐ(k) = U⁻ᵏ Dₐ Uᵏ .
~~~

With the visit it is the expectation of Dᵦ† Oₘ Dᵦ times a possible fixed sector phase z. Moving Dᵦ to the right of Tₐ contributes only such a phase since a·b = 0. Both branches return the visitor after one step. Their extra sector difference lasts just that step. Sector phases common to the visiting and nonvisiting calculations cancel separately at each wait.

For k ≥ 1 insert the definition of Dᵦ in Dᵦ† E(k) Dᵦ. First evolve back one step, translate by −b, evolve forward one step and translate by b. The result is E(k) + (Pₖ − Pₖ₋₁)b. At k = 0 there is no shift. Each ordered factor of Oₘ therefore acquires only a scalar. The factors need not commute. At m = n+1 the shifts [telescope](Pulse.lean) to (Pₙ−I)b. Consequently for **any** incident density operator, whenever the measured fringes are nonzero,

~~~text
Zvisit(n+1) / Zabsent(n+1) = z exp(i σ aᵀ Pₙ b) .
~~~

The first wait gives z. Divide it out. This step also permits a stable extra phase in the visit analyzer. A different analyzer drift at every wait could duplicate the effect.

## Price, turn and action

In the reverse experiment let W = g(2qE + q²) be the reported local price. Determine the unknown reporting factor g on the all-zero address word at age zero, independently for each charge. No identification of g with a reciprocal action is needed. For the difference Δ between moved and unchanged reports at 1–3, average all four other address combinations. Linearity removes the other two launches. By the crossed-price identity and reciprocity,

~~~text
pₙ = ΔW/(2g) = q ΔE = bᵀ Pₙ a = aᵀ Pₙ b .
~~~

A price together with a classical pulse response cannot by itself distinguish a change of action from a change of reporting unit. The independent phase comparison gives σ pₙ modulo 2π. The [reader](read.py) deletes the 12–16 blank entries before any calculation. Using only the earlier pulse differences and four corrected product measurements starting at release gives the [positivity interval](../../row_04/charge_release/electric_count/PROOF.md#count-and-scale) by the same estimator. The registered interval is inside [0.0185126, 0.0189049]. At p₉₁₈ = −0.42132510443 the spacing of possible scales is 2π/|p₉₁₈|, greater than 14. Only one interval intersects. The changed-action bank uses its own electric products, but the same relative prices. The mixed calibration is applied to the original registered packet.

The line check fits the angles after offset removal and the price contrasts independently on the constant, sine and cosine columns of all 26 pulse frequencies. Divide the complex coefficients frequency by frequency. The [rank proof](../price_spectrum/PROOF.md#distinguishing-every-travelling-line) excludes a missing line for this source and receiver. This check is numerical on the resolved branch. Unbounded independent phases per line can alias. Existence of one common local bracket, calibrated step timing and the regular radiative representation remain assumptions of the count.

## Error budget

Allow 10⁻¹⁰ absolute error per blank probability, including arithmetic. Each complex fringe has error at most 2√2 × 10⁻¹⁰ and measured length above 0.85. The four phases contribute at most four times arcsin of that ratio, below 1.5 × 10⁻⁹ radian including a rounding margin. For raw prices and electric readings allow 10⁻¹² per reported scalar. The reader bounds the relative uncertainty of 1/g from the quotient at age zero, then adds the two mean errors divided by 2g. Each p has uncertainty below 3 × 10⁻¹⁰. For a scale in [l,h] the error at calibration is at most

~~~text
(1.5 × 10⁻⁹ + h × 3 × 10⁻¹⁰) / (|p₉₁₈| − 3 × 10⁻¹⁰).
~~~

Including rounding gives 3.6 × 10⁻⁹. The earlier estimator retains its larger 10⁻⁷ allowance and all product and geometry hypotheses. The raw numerical agreement per line is a replay check, with no statistical confidence interval. Physical sampling to these tolerances is untested.

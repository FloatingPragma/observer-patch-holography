# What if the mobile charges can meet at the join?

**Opening one contact produces a joint signal that independent arm motions cannot give.** Two short local experiments predict its phase and its size after the charges move. The measured phase depends on the duration of contact. The inferred electric coefficient is 1/108 in all four preparations, and every nonzero pitch of the inferred mixed phase has the same coefficient.

[Probabilities](join_vertex.json) · [Propagation](join_vertex.py) · [Checks](test_join_vertex.py) · [Isolated join and changed-price control](transfer_vertex.md)

## 2a · The four-setting comparison at 1950

Use the [same source, exterior, routes and retained prices](transfer_vertex.md) on Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups with the registered [v4 contact](../../SPEC.md#the-local-comparison). In the middle of the flight use n continuing counts including waits. Either activate only 1951–1950 or keep its electric price with no exchange.

The launch contact makes packed P and a transfer T. A second visit can undo that transfer. If both changes have moved away the same visit can send another lower across. A terminal charge frequency alone would mix the paths. Supply two local phase settings and a comparison of spectator records.

* Just after launch and before routing multiply the lower at 1950 by x. Apply y at the same site after output routing and before the final contact. Independently take each of x,y equal to 1,−1,−i,i.
* Record success if 1950 has a lower and all fourteen holders outside the join have their packed labels. Every attempt remains in the denominator. This test permits both P and a transfer returning to the join to contribute. It gives zero to a remaining double transfer since the two right lowers cannot both be at 1950.
* Combine the four y rates with weights 1,−1,i,−i. The result is a fixed detector factor times the product of the conjugate packed amplitude and the transfer amplitude. Multiply by conjugate(x) and average over x. If the two amplitudes before the final pulse are p₀+xp₁ and t₀+xt₁, this extracts conjugate(p₀)t₁. The other launch paths cancel. A distinguishing mark at launch kills this comparison.

Thus the record measures the transfer-to-transfer block times a common factor including the packed return. The middle calculation retains all 64 single transfers, P and all 49 reachable double transfers. It drops the latter **only after the middle visits**, since the arms and bookings then preserve the numbers of lowers on each side. This is an unconditional interference measurement. Timing, routing, coherence and the spectator comparison are supplied.

## 1 · A local calibration, including loss to the other charge sectors

First omit flight. Route to (r,s) and back on the same copy for each of 00,01,10,11. Divide the active complex reading by the corresponding wait reading. Divide each ratio again by that of 01 to cancel the common packed return.

Let g denote the exchange angle and χ the electric price per squared cut. With one transfer the join reads −f. If both changes are at the join the next exchange changes this by −3. If both are away it changes by +3. When only one is away both labels at the join agree. The two unequal cases have respective half price differences

    d₀=(9+6f)χ/2,      d₁=(9−6f)χ/2.

Subtract the waiting price. On the original and exchanged words the generator is [[g,−g],[−g,g+2d]]. The amplitude to remain in the one-transfer block after n counts is

    Aₙ(d) = exp(−in(g+d)) [cos(nw) + i d sin(nw)/w],    w²=g²+d².

The normalized four answers in order are Aₙ(d₀), 1, 1, Aₙ(d₁). This comparison uses the actual coupling to both other sectors. In particular, taking a logarithm of the one-count survival phase alone would miss their contributions.

From just n=1,2 at each unequal setting,

    A₁²−A₂ = exp(−2i(g+d)) (1−|A₁|²).

Take −½ the argument on 0 < g+d < π/2 and subtract the [independent exchange calibration](turn_scale.md). Adding both inferred d and dividing by nine gives χ. The rounded records at nominal g yield **.00925925926** within 5×10⁻¹² for every field. This uses the common contact form and the quadratic interpretation of the two detunings. It does not supply those detunings to the reader. The two values predict the n=3 and n=4 amplitudes within 2×10⁻¹⁰. The mixed ratio at n=1 has magnitude near .50 and negative argument near 1.548 radians. At n=2 its magnitude falls below .009.

## 2a · Hold out the mobile comparison

Now release both arms for five sweeps, take **four** middle counts, and repeat the five sweeps. Each holder counts 24 writes after launch, excluding routing and detector operations. Send (a,0) and receive (0,j) for all 64 choices. Form the crossed matrix M of interference records above. Its second singular value goes from below 3×10⁻¹² with exchange parked to **.02156–.02385** with exchange active. Every separate evolution of both arms with a separable middle amplitude gives rank at most one, even with nonzero detector gains multiplying individual rows and columns. This excludes that explanation on these copies.

For the quantitative inference use the [ten-count pilot B](transfer_vertex.md) and calibrated gains. Compute B† M B† on each arm setting and take the entrywise active-to-wait quotient, transposed. The two flight factors and independent wait phases cancel by the crossed matrix formula. Call the resulting array X. Form Xᵣₛ X₀₀/(Xᵣ₀ X₀ₛ). This also removes the common detector and packed-return factors. The answer is one if either index is zero. On **all 49 other entries** it must be the same number Q=A₄(d₀) A₄(d₁), since the join sees only whether each change is at the adjacent holder.

| f | Predicted abs Q | Predicted −arg Q in radians | Measured second singular value |
|---|---:|---:|---:|
| −1 | .99992535 | .33224509 | .02156849 |
| −2 | .99971675 | .33039575 | .02195652 |
| 0 | .99998054 | .33286524 | .02265529 |
| −3 | .99922799 | .32734947 | .02384184 |

All measured Q agree within 10⁻⁹ on the rounded rates before display rounding. The negative argument per middle count varies between .08184 and .08322, despite the common χ. At χ=0 the exchange alone still gives a mixed phase at one count. At four counts its return is exactly one because 8g=2π. This counterfactual distinguishes the electric contribution to the four-count comparison.

The array of mixed phases is a single step on both axes. At every pair of nonzero Fourier indices on the eight addresses its normalized coefficient is (−arg Q)/64, since summing each nonconstant wave over indices 1…7 gives −1. The [changed price at π/2](transfer_vertex.md) breaks equality. This test uses calibrated address increments. A physical momentum-transfer scale and a change of coupling starting at a lightest free charge remain open. The result isolates a joint response on a supplied encounter schedule.

## Resolution

Allow ε=10⁻⁹ per probability including rounding. The launch harmonic costs below 3ε in complex distance. Direct wait magnitudes exceed .99. The active-to-wait ratios cost below 6ε since the true ratios have magnitude at most one. For the second division the reference magnitudes exceed .70 at one count and .0175 at two. The recovered A errors are below 18ε and 690ε. Since |A₁²−A₂|>.497, the half-angle error is below 750ε. Including the exchange uncertainty of 6.5×10⁻⁸ gives χ error below 2×10⁻⁷ on the assumed branch. The two-level generators differ by at most twice the sum of the g and d errors in operator norm. The unitary integral bound gives an error below .000015 on the predicted four-count product.

For the crossed readings the operator errors in B and M are at most 48ε and 24ε respectively. With norms below .29 and 1, each rotated entry costs below 30ε. All magnitudes exceed .0032. Thus each relative error is below .00001. A mixed ratio uses four factors and four divisors, so its absolute error is below (1.00001/.99999)⁴−1 < .000081. These are design tolerances assuming exact timings, stable transfer calibration, pulse phases and arm matching. A setting-dependent joint detector phase or error in the spectator record could change the inference.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$p.join_vertex"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_join_vertex" "$p.test_transfer_vertex"
~~~

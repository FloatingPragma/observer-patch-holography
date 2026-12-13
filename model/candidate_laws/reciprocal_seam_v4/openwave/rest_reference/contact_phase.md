# What does the second lower change?

**The same two holders can measure a phase for having both middle seats occupied.** From four sign means for each stock and one neutral transfer probability at count one, predict a separate return experiment at count three. With two lowers the return probability is **.265701**. An alternative that gives exactly the same motion for one lower and the same sharp two-lower probabilities at counts one and two predicts **.067126**.

[Source](contact_phase.py) · [Predictions](contact_phase.json) · [Independent checks](contact_phase_test.py) · [Free operation](../../SPEC.md#the-local-comparison) · [Single-stock comparison](README.md) · [Remaining energy offsets](../consensus/REFERENCE.md)

## Who compares what?

Use the deposited Level 1 chart of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Supply an isolated path in this order.

    18 — 28 — 66 — 25
       5    4    8        reciprocal priorities

The middle acts first, both outer pairs next, then the middle again. Every holder counts continuing records from release including waits. Use a fresh copy at each stop. A word such as 1100 reports occupied, occupied, vacant, vacant. Both stocks are lowers. Repeat separately with two neutral uppers and occupancy detectors.

For the charged case hold colours 1,2,3 on 0,3,1 and again on 27,24,2. Orient the whole chain 0 → 3 → 1 → 18 → 28 → 66 → 25 → 27 → 24 → 2. The electric reading is the cumulative charge in thirds, zero elsewhere. In particular the middle reads −3 on 1100 and +3 on 0011. Every other word has zero there. For uppers leave the surroundings vacant. All external prices are common within a preparation. Only the chart and priorities are archival. The launches, free follow-ups and sign comparisons are calculated.

## An end detector

Let A = 0110, B = 1001. Use both listed rows on the left pair with z = 1 and i separately. The last two rows repeat the test on the right.

| Sign holders | Static word X | Incoming Q | Hopped N | Charged means for 1, i |
|---|---|---|---|---|
| 18, 28 | A | 1100 | 1010 | .478594, −.520236 |
| 18, 28 | B | 0011 | 0101 | .558268, −.433630 |
| 66, 25 | A | 0011 | 0101 | .478594, −.520236 |
| 66, 25 | B | 1100 | 1010 | .558268, −.433630 |

Supply the coherent launch (X + z Q)/√2 including the appropriate writes. For example prepare (X + z N)/√2 on the stated end pair and use the booked whole exchange on the middle before release. It fixes X and sends N to Q. Keep no record of the choice. After one free count, the other two holders report their common labels on X and N. If either disagrees score zero. Otherwise the stated end measures the sign of the whole exchange including its write. Score +1 or −1. No trials are discarded.

Call this mean F(z). The surviving amplitudes are u_X/√2 on X and z t/√2 on N, where u_X is the phase on X and t the amplitude Q → N. Thus

    Z = F(1) − i F(i) = conjugate(u_X) t.
    T = −Z_A Z_B / |Z_A Z_B|              on the same end.

A fixed phase error in the relative 10 versus 01 setting of the preparer or analyser cancels. The two rows use opposite orientations. This requires the same settings and no dependence on the other pair. A record distinguishing the two launch terms kills both means. On these preparations |Z| > .706. Absolute error below .005 in each mean gives angle error below .021 radians in T by the disk bound 2 arcsin(√2 · .005/.706).

## What the phase measures

For one species write n and m for occupancy of the two active seats. In the active generator the diagonal exchange price is g(n+m)+w nm. Registered exchange has g = π/4 and w = −2g, since equal labels exchange without paying. The additive control sets w = 0 and retains the same hopping −g. The two operations agree identically on any sector containing at most one stock of that species. The control is a comparison within this two-symbol alphabet. It is no proposal for the full gauge operation.

Write s = 9/108 on the lowers and zero on the uppers. Temporarily allow an arbitrary additional diagonal price per occupied site, including unequal prices. In the first contact X stays fixed with diagonal price a_X. Each Q,N pair has a real symmetric two-by-two generator Hⱼ. Its transfer amplitude is

    tⱼ = i exp(−i tr Hⱼ/2) g sin Ωⱼ / Ωⱼ,
    Ωⱼ² = g² + (half the diagonal difference)².

Before adding site prices, a_A = 2s+2g+w, a_B = 0 and each trace is 3s+2g. In a_A+a_B each site appears once. Across the two traces each site appears twice. Therefore

    a_A + a_B − (tr H₁ + tr H₂)/2 = w − s.

On the stated preparation both sines are positive and T = exp(i(w−s)). Even with arbitrary site prices the product of the two ends gives exp(2i(w−s)) whenever both transfers are nonzero. Each end has the same possible sign reversal. The four-row receipt divides the product of the Z values by the two measured sharp transfer probabilities. A charged control crossing just one sine zero verifies why the half-angle needs a branch. On the neutral control the two detunings have the same magnitude for every fixed set of site prices.

Four holders are minimal here for testing a diagonal two-stock price against unrestricted additive site prices. With three holders each occupied pair has a different missing site. Any three pair prices can be reproduced by three site prices. The four-holder comparison above eliminates all four. This statement concerns exactly two identical stocks, vacancies and a single active contact.

## Predict the later charge reports

Use the original fields, identical contact coefficients on all three edges and no unknown site differences for this prediction. Assume the same w for upper and lower. Supply the branches −π < w ≤ π and 0 ≤ s < π. The left comparisons give w from the upper angle and s by subtracting the lower angle modulo 2π. These phase readings alone cannot select a full turn of s. That ambiguity matters because the three-count calculation uses s inside the detuning. The neutral sharp transfer gives g = arcsin √p on the short branch. The readings give w = −π/2, s = 1/12, g = π/4 in radians per comparison. The two angle errors above sum to less than .042, smaller than the predicted electric difference. These are model predictions with explicit calibration demands. No such resolution is claimed for the archive.

Now release 1100 sharply and ask whether 18 and 28 both have a stock after three counts, with no earlier measurement. Put

    Ω² = g² + s²/4,    f = cos Ω − i (s/2) sin Ω / Ω,    p = (g sin Ω / Ω)².

There are two contributing words at the start of the second count. Staying in 1100 gives f on each middle visit after stripping the common phase, and phase exp(−i(2s+2g+w)) on the outer visit. The other word 1010 contributes −p from the two transfers and exp(−i(s+2g)) |f|² on the outer visit. Its two ends have opposite detunings. Outer visits cannot connect these words since they preserve the number on each side. The predicted probability is

    | exp(−i(s+w)) f² − p |f|² |².

| Sharp 1100 return | Registered | Additive contact |
|---|---:|---:|
| Lower at count one or two | .500302 | .500302 |
| Lower at count three | .265701 | .067126 |
| Upper at count one or two | .500000 | .500000 |
| Upper at count three | .312500 | .062500 |

For **every** sharp input the first matching changes only the phase of A between the laws. The second differs by phases confined to fixed half-path occupancies. Neither changes any sharp word probability through count two. The third visit converts the accumulated difference to an occupancy reading. The tests verify the prediction by both full evolution and independent scalar propagation.

## Why this still leaves rest energy open

The pair comparison separates an interaction from the price of a moving single. A fixed price per lower adds the same phase to every alternative at the same count, including the new interference tests. It can change neither T nor the return. Even a strict birth with its full electric report trades a double for one upper and one lower. Increasing the lower and double prices equally preserves that conversion cost. A weak turn adds a charge reference whose price also needs a [separate calibration](../consensus/PORT.md). There is no absolute lower price, bound-state claim or particle assignment in this experiment.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.contact_phase" --mounted
.venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$p.contact_phase_test"
~~~

Omit `--mounted` to use the deposited chart alone.

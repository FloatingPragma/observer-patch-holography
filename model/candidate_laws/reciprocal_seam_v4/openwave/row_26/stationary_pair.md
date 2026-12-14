# Two local repeats determine every stationary shell comparison

**On this five-holder guide the two inferred shell means are equal exactly when the outer repeat stays unchanged.** A smaller inner repeat then makes both means increase. This result allows arbitrary coherence within a repeated sweep phase. A single prepared transfer from the correlated reference gives both means 16. Erasing its relative phase gives 18 and 26.

[Readings](stationary_pair.json) · [Certificate](stationary_pair.py) · [Tests](test_stationary_pair.py) · [Independent branch proof](full_branches.md) · [Conditional clock and bearing prediction](../row_27/equal_shells.md)

## 2a · The observers' comparison

Keep the [Level 4 release](contact_clock.md) on 291–290–481–483–480. The receipt pins the archive, manifest and [eight-slot reference](contact_tensor.json). Use three ordinary colours, the aligned four bases and fixed exterior. Number holders from zero. A acts on 01 and 23. B acts on 12 and 34. Remove the common electric phase. The preparation is stationary under BA, the two successive visits together. This condition concerns undisturbed propagation. Each terminal measurement uses a fresh copy.

At the A origin ask 290 and 483 on their respective contacts for the [colour repeat](live_source.md), with rates rₒ and rᵢ. Write o = 3−4rₒ and i = 3−4rᵢ for the outer and inner odd probabilities. These predict all eight [regional sign expectations](contact_tensor.md) in order,

    (o, o, (o+i)/2, i, (o+i)/2, i, o, o).

On other copies the first replies measure the site energies. The instantaneous pressures below refer to the same physical holder order for both origins.

    E = (2o, 2o+i, o+2i, 2o+i, 2o),        F = 0,
    S_A = (0, i, o, 2o−i, 2o),              S_B = reverse(S_A).

Thus the pressure averaged over the sweep is o at **each** holder. The measurement concerns means and linear responses. It does not determine the full outcome tables or certify stationarity by two repeats alone.

## Why stationary includes the repeated phase

Let R reverse the five holders. J = RA satisfies J² = BA. **J has no two opposite eigenvalues.** Here is a short exact certificate on all 243 columns. With X and Y temporarily denoting the two disjoint swaps in A,

    2J = R [X + Y − √(−1)(I−XY)].

Take the characteristic polynomial p of this Gaussian integer matrix. Reduce coefficients modulo 257 with √(−1) sent to 16. The [calculation](stationary_pair.py) forms traces of powers 1 through 243 and uses Newton's identities to obtain p. Every required integer divisor is invertible. Polynomial division finds gcd(p(z),p(−z)) of degree zero. The resultant is therefore nonzero after reduction and hence also before reduction. The [test](test_stationary_pair.py) repeats the check modulo 1009 with root 469 and verifies the formula against the release. The modular matrix updates use sums of at most four terms with entries reduced after each step, well inside signed 64-bit range.

Squaring therefore preserves the eigenspaces of the unitary J, including multiplicities. Any preparation commuting with BA commutes with J. Consequently after A its statistics are those of the reflected preparation. This holds without a rotation average. Equivalently J is a polynomial of BA. The converse assertion that every commuting operator must be such a polynomial would fail on a degenerate space.

Each active sign is preserved through its visit. Comparing before and after A by reflection gives the four consecutive signs (o,i,i,o). For local energy use the [continuity equation](stress_balance.md#1--local-balance-including-each-end). Summing over a sweep and over each prefix gives zero net energy current across its last link. That link is active once, with zero current, so its other current also vanishes. Every site keeps its q at both origins. On an idle interface the neighbouring q minus active odd rate must agree. Starting from q₀ = 2o, the four interfaces in order give

    q₀ = q₁−i,    q₁−o = q₂−i,    q₂−i = q₃−o,    q₃−i = q₄.

These yield q = E above. Each interior q is the active probability plus twice its isolated-turn slot, giving all eight entries. Finally E−S is twice the active rate at each site.

## Which transfers give equal shells?

Use the [directional entropy measurements](contact_tensor.md) at their supplied correlated reference. For each stationary direction δ use the [shell normalization](../row_27/equal_shells.md). Multiplying by the spatial weights at radius indices 1,2,3 and then by the indices gives the rest and pressure variations

    E_shell = (6,96,366) δo + (12,84,204) δi,
    P_shell = (6,60,210) δo.

Either visit gives these pressure moments because the weights are symmetric. The two consecutive averages, obtained by twice the adjacent energy differences divided by 3 and 5 respectively, are

    a = 60 δo + 48 δi,      b = 108 δo + 48 δi.

Hence b−a = 48 δo. At fixed outer repeat, the common value M is −192 δrᵢ. Absolute repeat errors ε per arm cost at most 384ε in the predicted difference b−a. This precision does not establish an exact zero.

**A coherent preparation.** Now let X and Y be the normalized [two launches](score_clock.md). Prepare

    ψ = [X + (−5 + √(−1)√11)Y/6] / √2.

Both vectors acquire the same phase −√(−1) in each visit. On their plane the outer odd effect compresses to [[3,1],[1,2]]/5 and the inner to its complement. The relative phase was chosen to match the reference outer rate. Mix an unlabelled fraction t of ψ into the reference. At unit fraction the two repeat rates are 2/3 and 7/12. The eight signs give (1/3,1/3,1/2,2/3,1/2,2/3,1/3,1/3). The direct and independent receiver entropy slopes agree with opposite signs. Per unit t the rest moments are (4,28,68), with zero pressure change averaged over a sweep. Discarding the phase by mixing X and Y equally keeps the same sweep phase and total active exposure but changes both repeats to 5/8. The two shell averages now differ by eight.

## 2b · Conditional prediction

For every stationary variation with δo = 0 and δi > 0, the [equal-shell implication](../row_27/equal_shells.md#2b--from-the-regional-responses-to-the-ray) applies **if** its independent spatial, monotonicity, pressure, clock and light hypotheses hold for that variation. The common M replaces 9.6 throughout. For ψ the predicted log-spacing slope divided by κ would be 8, with bend-to-spacing ratio 2(√15−2√3). Equal guide pressures do not by themselves establish physical radial pressure, nor do two measured contact probabilities determine a metric.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.stationary_pair"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_stationary_pair"
~~~

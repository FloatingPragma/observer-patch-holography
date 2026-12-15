# One visit excludes the same ordered calibration at the wall

**Observers 288 and 291 can tell at the next stop.** If 288–291–290 starts with the proposed ordered Gibbs marginal, the first A visit leaves odd probability .166727 on 288–291. The next target requires .242053. The two central triples in the [exterior balance test](exterior_balance.md) avoid this wall comparison.

[Three-colour identities and checks](test_order_limit.py) · [Pressure and boundary readings](pair_pressure.md) · [Order-averaged calibration](joint_regions.md)

## 2a · Read a neighbouring pair twice

Use the [Level 4 six-holder guide](six_radii.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Number 288–291–290–481–483–480 from zero. A turns 12,34 and B turns 01,23,45. Count continuing records including waits. Use independent copies at the matched stops, no intermediate marking and the same fixed exterior and charges.

Set P=(I−Swap)/2, T=(I+i Swap)/(1+i) and q=P_active+2 T_active† P_idle T_active at a triple centre. Test the full triple reference proportional to exp(−βq) just before each visit with the same β>0. The pair-pressure protocol measures each odd rate as one minus twice the shared-basis match rate. It also measures the second term using one isolated active turn on fresh copies.

Write C for the three pair projectors summed on the triple, D=q−C and k=√3/2. For the A target at centre 1, D=i[P₀₁,Swap₁₂]. At B the two links reverse. D vanishes on the symmetric and alternating sectors. On the 16 mixed directions C=3/2 and D²=k²I with equal multiplicities for the two signs. These identities follow by multiplying the permutations, checked with denominators cleared on all 27 words. The real symmetric part of exp(−βq) is constant in each sector. The purely imaginary antisymmetric part gives zero against any pair projector. Thus every pair reads p. For w=exp(−3β/2),

    Z = 10 + 16 w cosh(kβ) + w²
    p = (8 w cosh(kβ) + w²)/Z
    d = ⟨D⟩ = −16 k w sinh(kβ)/Z < 0,     ⟨q⟩ = 3p+d.

During A the only turn touching 01 is 12. Hence the actual next p₀₁ equals the isolated second reading at centre 1, (⟨q⟩−p₁₂)/2 = p+d/2. It cannot equal p at B. This also applies by reflection at centre 4. Either end alone suffices, with no periodicity requirement. At β=2 ln(2)/3 the values are p=.24205256 and d=−.15065131. At least one of these two comparisons must miss its target by |d|/4 in odd probability, or |d|/8=.0188314 in match rate. Include measurement and preparation errors in that budget. At β=0 the uniform six-holder preparation attains both targets.

## Sharp bound for full marginal errors

The entire left triple evolves by T₁₂ during A, even with external entanglement. Write X=T₁₂ D_A T₁₂†=P₀₁−P₀₂ and Y=D_B. They anticommute, so X−Y has absolute value √2 k on the mixed sector and vanishes elsewhere. The transported A target minus the B target equals

    −w sinh(kβ) (X−Y)/(k Z).

Their trace distance is |d|√(2/3). Thus the larger trace error over the two stops is at least **|d|/√6 = .0615031**. The bound is attained for this pair of stops by preparing the midpoint of the A target and the B target pulled back through A. For 2n successive stops starting at A, the mean error at this end obeys the same lower bound by summing over disjoint pairs. Attainment for a longer history is not asserted.

## The pressure check

If all four interior targets held, the [momentum balance](pair_pressure.md) gives the following rightward currents.

| Face | A | B | Mean |
|---|---:|---:|---:|
| Left wall | 0 | 2p | p |
| 23 | 4p+2d | −2p | p+d |

Momentum in holders 0 through 2 would gain −2d per sweep, incompatible with a periodic preparation. More generally suppose every pair and isolated odd rate in the four triples misses its target by at most ε at the 2n+1 stops from A to A. The current difference summed over one sweep costs at most 8ε in error. At each endpoint the signed momentum sum q₀−q₁+q₂ differs from 2p by at most 8ε. Thus 2n|d| ≤ (8n+16)ε. Even the pressure comparison rules out extending the calibration indefinitely at smaller error than |d|/4.

This exclusion concerns the ordered full marginals or the stated rate predictions. Matching only a spectrum, using C instead of q, or resetting the material between visits changes the test. It neither rules out the central pair nor supplies metric stress.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_order_limit"
~~~

# What can the last holder learn about the two sources?

**One terminal charge comparison can detect coherence between the two complete sources.** With a calibrated preparation phase it also measures how the price changes when the companion and its neighbour trade places. The same detector is insensitive to a rest price carried unchanged by either stock. The separation instrument sees a strong change even when this local price is constant.

[Records](price.json) · [Calculation](price.py) · [Independent checks](test_price.py) · [Separation trial](GAP.md) · [Earlier collective comparison](../local_energy/SCALE.md)

## One terminal reading on four preparations

Use the same signed N and P preparations including their compensating upper and lower, respectively. Place the ten at indices 347 through 356 on the [enrolled path](../local_energy/BINDING.md), or move the first six left by 12 or 113 sites as in the gap trial. The intervening seats are vacant. Use zero incoming field and the signed electric writes. Supply coherent combinations (N + z P)/√2 for z = 1, −1, −i, i with their relative phases calibrated and no record of the alternative. Both arms have identical total inventory and charge.

On fresh copies record the lower frequency p(z) at **1557804380** after one matched count. Its neighbour **1557804374** takes part in the registered exchange. All four readings use the same endpoint detector. Define

    Z = [p(1) − p(−1) + i(p(−i) − p(i))]/2.

These two differences recover the matrix element of the evolved lower projector between N and P. Marking the source alternative on another record would give zero for both differences. The result asks for no collective terminal weak-label reflection. The coherent source setting remains supplied.

## Which alternatives contribute?

For each placement the active pairs start at zero-based occupied indices 1, 3, 6 and 8. Only the final exchange can affect the terminal charge in this count. The other factors commute with that measurement and preserve the final link field. The two interfering words must agree at the first eight sites. The last pair must therefore be lower–upper on N and upper–lower on P. On those alternatives the first six have four colours, one upper and one lower, so their cut reads **+1** in thirds.

In the [signed launch](../../research/tie_code/study.py) the minority weights are (−1, 2, −1) divided by √6. The two possibilities for the minority in the first two triples exchange their weights. The last weak slot is at the last site of its triple with weight 1/3. The matching signs of the remaining orders therefore give (−2−2)/18 = −2/9 as the total overlap before the final pair factors. The explicit 3,888 words per source give the same sum.

In the order lower–upper, upper–lower the electric reading on the last cut goes from 0 to +3. Let Δ be the second minus first diagonal price, d = Δ/2, w² = g²+d² and s = sin(w)/w. After dropping a common phase the last row of the pair exponential is (i g s, cos(w)−i d s). Thus

    Z = (2/9) [g d s² + i g s cos(w)].
    p_transfer = g²s²,       Δ = 9g Re Z / p_transfer.

Take p_transfer on a sharp copy of a matching lower–upper word. This is the [registered two-word calculation](../../SPEC.md#the-local-comparison) since the rest of that matching factors. The transfer is .49969808. The complete 113,400-word simulation gives the same Z to 10⁻¹² at all three placements. In order of z above the endpoint probabilities are .339304, .327522, .444368 and .222458.

## Does the distance affect this charge comparison?

On separate copies also compare the coherent packed and displaced paths, undoing the displacement with the same booked swaps as in the gap trial. Form the same contrast from the **joint** probability of a lower and an odd path reply, retaining all attempts. The relative phase from D extra cuts is −DχF². Only F = 1 contributes to Z. The joint contrast must therefore be Z sin²(Dχ/2). The direct simulation includes all cut classes.

| Gap D | Re Z | Im Z | Joint real | Joint imaginary |
|---:|---:|---:|---:|---:|
| 12 | .00589107 | .11095481 | .00001816 | .00034210 |
| 113 | .00589107 | .11095481 | .00147047 | .02769541 |

The electric separation phase accounts for the change. This measures the response of a particular charge sector. It cannot isolate running of an interaction or its onset from a lightest charge.

## A bound and a reference ambiguity

Allow a constant extra diagonal difference ε on the final lower–upper pair, shared by the sharp and coherent trials and independent of the other eight labels within each placement. Keep the same g, coherent weights and electric write. Then ε = Δ−9χ. Using the [bridge intervals](../local_energy/BRANCH.md) and assuming each terminal probability is within 10⁻⁵ of the simulated value gives **|ε| < .000172 radians per count** by interval division. An added .01 would move Re Z to .006597. The bound is a sensitivity calculation under those assumptions. An unknown source phase rotates Z. Since |Z| = 2√(p_transfer(1−p_transfer))/9, that phase could even hide reversal of the diagonal difference.

This rules on a price that changes when the final two labels trade positions. Moving an upper as a reference, including through a sequence of booked swaps, keeps its portable price on the full preparation. More generally let all fixed-count histories carry the same totals and let the charge, recoil and clock instruments preserve those totals. Every controlled spatial impulse and free interval then commutes with a scalar per total stock. In a transition frequency between two momenta that scalar subtracts out as well. Recoil could still determine a mass **if** an independently calibrated momentum and dispersion relation fixed it from the difference. The [earlier recoil comparison](../../../reciprocal_seam/openwave/row_14/independent_mass/README.md) used different dynamics. No such dispersion premise is supplied here. The result leaves both isolated rest energies open.

## Replay

New simulations on `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Level 1 calibration on release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Run from RER, omitting `--mounted` for the deposited inputs.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.consensus.price --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_price.py

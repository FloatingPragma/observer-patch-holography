# Can the middle field tell which way work went?

**It gives the wrong direction on one of two stationary pairs.** On both, the middle field gains energy. On line 30 a neighbouring exchange loses more. The two local comparisons together recover the full change in the active generator over one clock cycle.

[Records](switch_signed.json) · [Calculation](switch_signed.py) · [Checks](test_switch_signed.py) · [Six-holder comparison](switch_pair.md)

**[Over 8,000 continuing records](../row_13/cycle_work.md)** the sign disagreement occurs in 46 of 100 twenty-sweep blocks on a separate released input. The corrected cumulative price still rises past the independent comparison.

## What the holders compare

Use the [twelve-holder guide](../row_13/fragment_meter.md) from 1557806156 to 1557806862, zero exterior, parked faces and all electric writes. This simulated follow-up uses Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Supply two isolated colour determinants on six holders each with the [uniform neutral order](fragment_flow.md) K = 1. Use the same [zero-based line](count_energy.json) on both sides, 30 or 28. These are the minima selected by the continuous-duration and four-delay prescriptions respectively. The test uses the measured sweep phases to identify the lines and needs no choice of whole turns.

At counts 0 and 4 on independently stopped copies, 1557804864 and 1557804352 compare their middle electric write F₅ in thirds of e. On separate copies 1557804672 and 1557804864 measure the odd sign of exchanging their reports, including the matching field write and colour action. This coherent comparator is supplied. No terminal selection is made. In the isolated control the last exchange is replaced by an electric wait. Both lines then return with their predicted phases and give zero mean cycle work.

| Pair | Change in ⟨F₅²⟩ / 108 | Odd probability on link 4, before → after | Exchange change | Work into the guide |
|---|---:|---:|---:|---:|
| 30 × 30 | +.025080 | .959728 → .675117 | −.447066 | **−.421986** |
| 28 × 28 | +.010158 | .182413 → .296791 | +.179664 | **+.189821** |

## Why two comparisons suffice

Write Dⱼ = Fⱼ²/108 and Xⱼ = (π/4)(I − Sⱼ), with Sⱼ the local exchange. The first active generator H_A is the sum of all Dⱼ plus X₈ + X₄ + X₀. Each of the four visits preserves its own generator. Summing the changes at the four switches, including the return to A, therefore gives Δ⟨H_A⟩. The receipt computes these changes separately, in generator units with one continuing record as the duration unit.

Relative to the isolated return, the joined output differs by

    V = exp[−i(D₅ + X₅)] exp(iD₅).

Every other cut commutes with the middle exchange. The first matching's exchanges on links 8 and 0 also commute with V. Thus H_A − D₅ − X₄ has its entire distribution unchanged. Since the isolated return is stationary, the mean work is exactly

    Δ⟨H_A⟩ = Δ⟨F₅²⟩/108 + (π/2) ΔPr(odd on 4).

The middle starts at zero and one exchange gives squared readings 0, 1, 9 or 16. Absolute errors of .001 in each probability at each stop change the inferred work by at most 2 × .001 × (26/108 + π/2) < .00363. This preserves both signs. The receipt contains calculated probabilities rounded to 10⁻¹⁰. A single cycle on supplied stationary fragments establishes no conserved breakup threshold, rest mass or sign for later cycles.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -m "$p.switch_signed"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_switch_signed"
~~~

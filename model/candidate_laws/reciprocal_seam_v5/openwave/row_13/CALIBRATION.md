# Four collective motions and what a split would cost

[The ten homes](README.md) · [Sweep and prices](../../base/calendar.py) · [Full spectrum](steady_floor.json) · [Divided path](steady_bridge.json) · [Two end homes](steady_end.json) · [Checks](test_lines.py)

This note holds the numerical calibration behind the [ten-home apparatus](README.md). It concerns matrices of the [release](../../SPEC.md#release-and-detection) on ten occupied homes, 1557806147 to 1557806862, whose contacts and priorities come from Level 202. The preparations, waits and detector settings are supplied. No global clock enters. Four matched counts make one sweep.

## The conserved price

On fresh copies stopped before each visit, add the squared electric cuts in thirds divided by 108 and π/2 times the odd frequency of each active exchange. Pull the four sums back to the start of the sweep and call the result D. Let U be the sweep and P_λ its phase projectors. The stationary price is

    F = Σ_λ P_λ D P_λ,     U = Σ_λ λ P_λ.

F commutes with U. Averaging the mean of D over successive sweeps gives F, because distinct phases cancel in a geometric sum. Every conserved comparison that agrees with D on all stationary preparations equals F.

**Four lines lie below every split.** The neutral sector has 1,260 charge arrangements with five colour components, 6,300 amplitudes. The lowest stationary prices per sweep are

| Order | Price | Below the cheapest independent division |
|---|---:|---|
| 1 | 3.006056 | Yes |
| 2 | 3.068161 | Yes |
| 3 | 3.852474 | Yes |
| 4 | 3.904695 | Yes |
| 5 | 4.115637 | No |

**Remove one exchange and keep its electric wait.** Each side then holds three positives in an alternating colour tensor, one lower and its share of the two uppers. The stationary price adds on the two halves, also for entangled halves and equal product phases. The minima per sweep are

| Division | Left | Right | Sum |
|---|---:|---:|---:|
| 4 + 6 | 2.543306 | 1.740746 | 4.284052 |
| 5 + 5 | 2.052517 | 2.052517 | 4.105034 |
| 6 + 4 | 1.740746 | 2.543306 | 4.284052 |

Withholding another link changes the apparatus and can reverse the order of two inputs. The mean price of CCCLUULCCC is 9.457246 at 4 + 6 and 10.085359 at 5 + 5. That of LCCCULCCCU is 9.998518 and 9.935367. C denotes a positive rank, L a lower and U an upper. F is therefore no energy for opening a link.

**Leave all nine exchanges on.** Let S project onto one alternating determinant on the first three positive ranks and another on the last three, in all 1,260 layouts. For the first eight lines v_i with prices f_i put s_i = ‖S v_i‖². Cauchy bounds the weight of any split input y = S y on line i by s_i, and every other line costs above 4.55. Hence

    ⟨y, F y⟩ ≥ 4.55 − Σ_(i=1..8) (4.55 − f_i) s_i > 4.42

at all four stops, with .0001 allowed per price and .000005 per projection. A release supported on the four lines can never evolve freely into such a split.

## What two end homes can exclude

Number the homes 0 to 9. Homes 8 and 9 count a hit if both report the same positive colour in a common chart. Suppose the ten had split into two neutral colour determinants within the last seven counts before a stop just after the first matching. Working back through the contacts, the two reports then come from seats 6 to 9 only. These belong to the right part, whose three positive colours all differ. No hit is possible.

For earlier splits let Y carry a split input forward by the lag and let B hold the products of alternating triples. The largest absolute row sum of B†Y†EYB/2 bounds every hit probability, with E the even exchange of the last pair. Allow 10⁻⁵ operator error. Over all 720 neutral layouts the bound stays **below .061** through lag eleven. At lag twelve the sharp neutral layout 1 5 4 1 4 1 | 5 1 1 1 reaches .164591. On the colour orbit an equality test has half the expectation of E: both alternating triples turn by common phases under a change of colour basis, so equal pairs count 3p where the symmetric space counts 6p.

## A delay that reads F directly

On the four lines, wait n whole sweeps before the ordinary reading of D, with n drawn from the pairs (j, 29 − j) for j = 0, 2, 3, 4, 10, 12, 14 and pair weights .221170, .025237, .165437, .070411, .061865, .262865, .193015. The six beats between the lines cancel, so the mean is F. No distribution within 28 sweeps can do this. With delays shifted to integers t from −14 to 14 and the six phase differences θ, the combination (.9871, .0114, .3975, −.2787, −.0938, −1)·cos(tθ) exceeds .0234 at every t, while cancelling all six beats needs mean zero.

## Numerical scope

Trial columns come from the real combination Re U + .271 Im U in two reflection sectors. Each is then tested on the physical sweep. For a unit column x_i with unit phase z_i let ρ_i be the norm of U x_i − z_i x_i plus 1.1 × 10⁻¹⁰. The smallest chord between trial phases exceeds 1.6 × 10⁻⁷ and each ρ_i is below .005 of its nearest chord g_i. Since U is unitary, the disjoint disks around the z_i hold one true phase each and exhaust all 6,300 dimensions. The column error is at most √2 ρ_i/(.995 g_i). The visit norms add to at most 4 × 172/108 + 9π/2 < 21, so a price moves by less than 65 ρ_i/g_i. All other prices exceed 4.55 after this allowance. The divided halves have phase chords above .0038 and an allowance of 10⁻⁶ per side. These are conditional numerical enclosures under the stated evaluation error of 10⁻⁸ per price. Exact conservation refers to the true lines.

The receipts store integers in units named by `unit`. [The checks](test_lines.py) recompute the four lines by sparse exponentials, both halves of each division and the layout at lag twelve. `calendar.read()` repeats the full eigensolve.

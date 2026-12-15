# Does a contact measured with two marks predict three-mark reports?

**Yes, on the 24-holder colour guide.** From one pair experiment at separation 3, calculate the relative exchange phase at 6. Withhold three of the eighteen launch columns at write six. The other fifteen and the launch readings predict those three to within 4×10⁻¹⁴ in the calculation. An extra sign acting only on three adjacent marks leaves every pair experiment intact and changes the held answers by as much as .088.

[Records](three_wave.json) · [Replay](three_wave.py) · [Contact and prediction checks](test_three_wave.py) · [Exact rank check](test_three_wave_rank.py) · [Two-mark measurement](mixed_probe.md)

## 1 · The interaction from the source

Take the [single waves and two-mark contact equation](mixed_probe.md) with arbitrary real labels x and y and difference d=x−y>0. The v4 encounter acts as exp(−iπP_odd/2). After removing the independent wave propagation, substituting the spinors in the contact equation yields the symmetric coefficient (d−i)/(d+i) and the antisymmetric coefficient −1. This also covers two identical 2 marks in the symmetric channel. The odd coefficient follows from the two independent antisymmetrized singles, even if a particular component equation becomes singular. On the ordered letters let P exchange neighbours and P₊, P₋ project onto its signs. The scattering matrix and its action on the stated branch are

    B(d) = (dP−igI)/(d+ig) = exp(−i A(d)),
    A(d) = 2 arctan(g/d) P₊ + π P₋,       g=1.

This is a dimensionless action for crossing on the propagating modes, modulo phase branches. The microscopic turn fixes it. The calculation below independently recovers g from the [deposited quadratures](mixed_probe.json) at x=1.5, y=−1.5, using only the first sweep. A continuous field Lagrangian would require further information about the time and spatial limit.

**Why a relative phase at double separation is constrained.** Allow an unknown finite nonzero g(d) and set h(d)=d/g(d). Suppose the outgoing wave orders are connected by successive pair exchanges depending on the differences, with the same P₊,P₋ convention. Reversing three waves can use neighbouring swaps 12,23,12 or 23,12,23. Remove the common scalars and put a=h(d), c=h(e), b=h(d+e). With P and Q the two transpositions, the difference is

    (I+iaP)(I+ibQ)(I+icP) − (I+icQ)(I+ibP)(I+iaQ)
        = i(a+c−b)(P−Q).

On the three orders of 223, P−Q is nonzero. Agreement on all three requires b=a+c. Thus g(6)=g(3). If the relation holds on all positive differences and h is continuous, h is linear and g is constant. The equation alone leaves a common scalar phase free. The calibrated odd response fixes it here. This uses the [standard Yang–Baxter test](https://arxiv.org/abs/1606.02947) as in the [displacement comparison](../row_26/strain_work.md#1--which-spacing-is-additive), here applied to released waves.

## 2a · Compare actual releases

Use the prepared 24-holder path, background 1, equal charges, fixed exterior and zero internal flux of the [two-mark experiment](mixed_probe.md). The first active layer serves 01,23,… and the second 12,34,… . Count every local write, including waits. Take labels (4,1,−2). Their adjacent differences are both 3. For each of six orders π and each position of the letter 3 among 223, launch the normalized product of the three corresponding one-mark amplitudes at ordered sites i<j<k. Keep the assigned letter order. No scattering matrix enters any preparation.

On separate copies coherently superpose that launch and the blank with equal amplitudes. For each receiver triple and terminal letter order, record X+iY for the required left letter times X for each of the other two, using separate real settings. Use the [same sign definitions](mixed_probe.md) and keep zeros. Each term flips three occupancies, so it cannot connect two three-mark words. Only the amplitude against the blank contributes. Relative phases, detector alignment, stable relative gains and the individual launch norms are supplied.

Form the matrix Mₜ with these means multiplied by the respective launch norms, one column per input. The product Λ of the three separately measured one-mark sweep phases removes free travel. For each adjacent inversion place the appropriate B on the left of the previous coefficient. Stack the resulting three-by-three blocks, starting with I, into W. Since contacts within each layer are disjoint, each contact is either a single independent update or exactly the two-wave matching equation. The two paths to reversed order agree. Thus the interior prediction is

    (M₂ₙ−Λⁿ M₀) W = 0.

* **Check the coefficients independently.** Use the ten triples within 8…12 at write two. With I fixed at the first block, the other fifteen rows of W are uniquely determined. The exact test already gets rank 15 on (8,9,10), (8,9,11), (8,9,12), (8,10,11), (8,11,12). Fewer than five triples cannot give fifteen rows. The proof gives three kernel vectors. The reverse propagation test finds a nonzero minor modulo 65537 with i mapped to 256 and every denominator invertible. Thus the ideal rank is exactly 15. With (9,10,11) added, the pair-sign control has rank at least 17 and the triple-sign control has rank 18.
* **Hold out three late columns.** Use every triple within 11…15 at six. The receiver regions at two and six are clear of the ends. In each row of M₆ predict columns 1…3 by Λ³M₀W minus the other fifteen contributions M₆[:,4…18] W[4…18,:]. Divide by the respective preparation norms. The weights here use the pair calibration alone. The other fifteen late columns are measured inputs to the comparison.

| Evolution | Predicted first complex mean at 11,12,13 | Recorded mean | Largest absolute error across 90 held means |
|---|---|---|---:|
| v4 | −.00606−.01622i | −.00606−.01622i | <4×10⁻¹⁴ |
| Extra sign on each active marked pair | −.03076−.03168i | .00509+.00827i | .08438 |
| Extra sign on consecutive triple after each first layer | −.03190+.02280i | .01000−.00033i | .08801 |

Both alterations are controls outside v4. The second preserves all one- and two-mark readings. Each block of W is unitary, so a column has absolute sum at most 6√3. The ratio of largest to smallest launch norm is below 1.08. With weights, gains and Λ fixed, simultaneous absolute errors ε in the original complex means cost at most 2×1.08×6√3 ε in the residual including the held reading. At ε=.001 this is below .023. Calibration uncertainties would need their own allowance. The receipt gives expectations and one reconstructible row per setting. All other rows regenerate from the script.

**Scope for OW-23.** Changing the electric coefficient to zero affects none of these zero-flux equal-charge inputs. The [charged test](flow_vertex.md) can distinguish that change. The colour result tests a specific interaction and its consistency over three marks. It leaves a physical electromagnetic threshold and a change in strength under momentum transfer open.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.three_wave` from the repository root.

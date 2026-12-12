# How much work must the supplier cover?

**On a fresh Level 202 preparation the mean field bill vanishes, but its standard deviation is 0.412918 field units per transfer.** The two ends can recover both numbers with four reversal rates, even though this apparatus fails the single-frequency test. The calculation checks what an isolated supply would have to do. It does not assume that the registered opening isolates such a supply.

[Probabilities](work.json) · [Mounted replay](work.py) · [Cut and variance checks](test_work.py) · [Lean algebra](Work.lean) · [Two partners and their detector](README.md) · [Mean balance on another catalogue contact](../../../../row_26/catalogue_source/opening/NOTE.md)

## The smallest change on the five tested layouts

Use release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. At footprint 79044661257994 add 1553752000 to the short addresses. A is 664 and H is 688. The archive supplies the contacts, initial stock readings and order. The following charge arrangement, balanced gradient, c5 ground and comparisons are simulated.

For a transfer of three thirds, the field change in the mean is ((v+3)²−v²)/36, where v is the initial signed reading from A toward H. Zero requires v = −3/2. Grounding one potential and solving the outward equations on the [five apertures](../README.md) gives common denominators 7, 7, 1141, 546 and 1141 for that contact’s response to integer charges. Only the face across 996–999 admits the required half.

Start from the [three-loop preparation](../medium/README.md) with A double, H and B vacant and 968 upper. Put vacancies on the four added sites. Keep the same inventory, those four named labels and the original service order. The earlier A–996 comparison must return both inputs unchanged. Of the placements of the six colours and second lower, four signed layouts meet the conditions. Exactly one changes just four charge readings, the minimum. Exchange the labels at 996 and 999, and at 1016 and 997. Prepare the corresponding stationary gradient independently. A bare swap could leave radiation.

The mounted ranks at A are 1 toward 996, 4 toward H and 5 toward B. With a single at 996 the first comparison is quiet. A and H split, with transfer probability ½. Every subsequent primary comparison is quiet. Keep both collar coins. On transfer the mean reading flips from −3/2 to +3/2. The stationary field loses **79/1092** and the radiation gains **79/1092** on average. The idle alternative has no field change.

## Two waits suffice even with several frequencies

On fresh copies keep the opening coherent until the [inverse test](README.md#preparation-and-detector). Use both outcomes of that test at each setting. For the energy comparison on separate copies condition on transfer. With the known sharp stationary opening and c5 ground, the idle arm is the reference. The transfer displaces each oscillator. In its final stationary frame the independent occupation numbers Nⱼ have Poisson means qⱼ. The observable field bill in that arm is the difference of the conserved quadratic readings,

    W = S + Σ Ωⱼ Nⱼ,     Ωⱼ = sin θⱼ / h,     h = 1/3.

S is the stationary change. Use the c4 phase convention with no extra relative phase. For Cₙ = (2Xₙ−1) + i(2Yₙ−1), the [return overlap](README.md#inverting-the-rates) gives

    mean W = −arg C₁ / h
    variance W = −log |C₂| / (2 h²).

Indeed −log |C₂| sums qⱼ(1−cos 2θⱼ), which equals 2h² Σ qⱼ Ωⱼ². [Lean](Work.lean) checks the finite sum and the consequence of trial-wise compensation. The Poisson law, paired clock, calibrated inverse and field work interpretation enter separately. A random phase or loss of the path record to the environment can also reduce the contrast. The variance inference requires the stated coherent preparation and readout.

| Prior preparation | Mean change on transfer | Standard deviation |
|---|---:|---:|
| Original, A to H | −1/84 | 0.411846 |
| Original, A to B | +3/28 | 0.411846 |
| Other negative moved, A to H | +11/84 | 0.411846 |
| Add the face with vacancies only | +1/1638 | 0.412918 |
| Same face, four charge readings changed | 0 | 0.412918 |

On the balanced opening (X,Y) is (0.99416156, 0.5) at one record and (0.98132726, 0.50891449) at two. The second visibility is about 0.96282. The [independent test](test_work.py) obtains the variance by projecting the incoming vacuum covariance onto the one serviced link. The readout also separates an idle field with C₁ = C₂ = 1. At probability errors ≤ 0.00001 and visibility above 0.95, the phase and log errors are below 0.00003, giving a mean error below 0.00009 and variance error below 0.000135. These are prospective tolerances. The zero follows from exact geometry.

## When would the stationary field pay the whole bill?

For a sharp incoming total and exact energy balance in every outcome, the rest of the apparatus must have a complementary change with **the same variance**. On 96.9691% of transfers the output has zero radiation quanta and the field loses 79/1092. In the other transfers even the least expensive quantum costs more than 1.76. This rules out paying each transfer with a single sharp, fixed material difference alone under those hypotheses. A supply could fluctuate, or the process could lack the assumed isolated energy balance. No such extra payment has been measured in the archive. A mean balance assigns no resting energy to the single.

## Three short checks on the original loops

* [Equilibrium](test_work.py). With no radiation, the lower-at-H to lower-at-A odds are 0.970368 even though H costs less. The separate placement at 968 has zero opening probability. Including radiation gives equal odds for H and A. These are preparation probabilities. They fail the positive-temperature Gibbs comparison on these three placements. Even a faithful [equilibrium reference](../../../../../../../../Lean/Thermodynamics/GibbsReferenceEnergyIdentification.lean) leaves an additive constant.
* [Clock](../ringdown/test_local_clocks.py). The two shared contacts each see one pure oscillator on the calibrated vacuum. The four boundary contacts see a mixture. For their canonical pair let V be the covariance and Y the one-record symmetrized cross-covariance. A closed modular rotation would preserve area. Instead det(Y V⁻¹) = (147−√406)/130 < 1. This local clock interpretation supplies no calibrated difference of proper times.
* [Charge](../medium/test_tours.py). Read A toward 996, B and H one record apart, repeating the tour three times on fresh copies. A neutral circulation can give totals −3, −3 and 2071/243 in thirds. The weighted average with weights (729,1342,729)/2800 removes the oscillation exactly. A static offset supplied by hand can imitate all three totals. A further exchange with B carries a real charge to B and leaves that offset at A.

Reproduce from RER with the adjacent Collider and [mounted archive](../../../../../RUNS.md#local-data-and-collider).

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support
python3 -B -W error -m "$m.fringe.work" ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.fringe.test_work" "$m.ringdown.test_local_clocks" "$m.medium.test_tours"
cd Lean
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_02/light_balance/support/fringe/Work.lean
~~~

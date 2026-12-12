# Does the stored field work pass a mechanical boost test?

**A single reversible exchange gives different responses after one and two records.** Fix the scale on the first response using the [independent field beat](../../../../../row_26/catalogue_source/transfer/support/static/beat/NOTE.md) of 1/6. The second gives **25/216**. For every nonconstant weighting of the six storage contacts, the second result is more than 20% low. This tests a proposed energy moment on the cut. It leaves the momentum of the complete apparatus open.

[Reading table](readings.json) · [Replay](measure.py) · [Independent full-face test](test_boost.py) · [Finite implications](Boost.lean)

## The one-contact experiment

Use the [two screened centres](../../../../../row_26/catalogue_source/transfer/support/static/NOTE.md) on Level 202 footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, blocks 1485 and 1486. Manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Omit 1553752000 from addresses. The archive supplies the contacts. The preparation, swaps and continuing c3 and c6 clock comparisons are simulated follow-ups. All displayed means are calculations.

Keep the two lower singles at 916 and 924. In the low setting their six positive neighbours screen them. In the high setting move those neighbours outward across the six contacts in the reading table. Both settings use the same stationary background fluctuations with zero mean. The six electric readings towards the original positive neighbours are all zero on low and all one on high. These are in thirds of the electric unit. The full static work increases from 1/6 to 1/3. The separate order experiment measures the difference through its phase, −1/18 per count at step h = 1/3.

At 917 exchange with 919, wait one free record, then exchange back. This restores both stocks. Read 917 towards 919 immediately after restoration or one record later on another copy. Compare with an idle copy at the same age. Neither lower participates in a swap. The reversed charge order in the two settings supplies opposite impulses.

| Mean at 917 | After one count | After two counts |
|---|---:|---:|
| Low, idle | 0 | 0 |
| Low, exchange and return | −1/9 | −25/162 |
| High, idle | 1 | 1 |
| High, exchange and return | 10/9 | 187/162 |
| High change minus low change, divided by 4n | 1/18 | 25/648 |

Here n counts the free records. The last row is the measured combination Dₙ. If each mean has absolute error at most 0.01, the errors in D₁ and D₂ total at most 0.015, less than their separation 11/648. No sampling precision is assumed. With all six exchanges together both changes vanish, since the temporary field stays stationary. With only the exchanges starting at 919, 1048 and 913, sum the three signed differences before dividing. The responses are 2/9 and 85/648, giving a held value 85/864.

## Why compare two delays?

In natural units let K be a proposed first moment of energy along an axis and Kₙ its free evolution after n counts. A complete [symmetric stress with conserved momentum](../../../../../row_26/catalogue_source/stress/total/retained/ledger/pump/force/boost/NOTE.md) on an isolated system gives Kₙ − K = nhP. If K also generates physical boosts, the derivative of longitudinal momentum with respect to rapidity reads energy. This last step needs a physical implementation of the [frame transformation](../../../../../../../../../Lean/Geometry/CompositeMomentumCovariance.lean). With the sign chosen so that −i[K,P] reads energy, the difference between high and low would obey

    Dₙ = −i Δ⟨[K,Kₙ]⟩ / (nh) = Δ⟨−i[K,P]⟩.

In particular changing the delay must preserve Dₙ. A common conversion of time, distance or gain cancels from that test. The [Lean implication](Boost.lean) needs only linearity of this reading and the moment law at the two delays. The OPH frame result does not identify an electric drive with an actual boost.

## How the booked exchanges read this commutator

Test K = Σ xⱼ Eⱼ²/36 on the six contacts. The weights x are fixed real numbers. The table uses weight one at 917 and zero elsewhere. Let a be the vector of these weights on the oriented contacts, extended by zero elsewhere. Set L = C A⁻¹ Cᵀ for face incidence C and face areas A. The [declared field step and bracket](../../../../../../SPEC.md#declared-construction) give

    [E(0),E(1)] = iκh L
    [E(0),E(2)] = iκh (2L − h²L²),     κ = 18.

Indeed the first electric advance contains h C A⁻¹ times the incoming magnetic flux. The next follows from E(2) = (2I − h²L) E(1) − E(0). Between the two stationary preparations the weighted squares differ by a constant and a linear term aᵀE/κ in the common fluctuation coordinates. The commutator of the common quadratic terms cancels. A linear term against a quadratic gives a linear expression of zero mean. Thus

    D₁ = aᵀL a / 18,        D₂ = D₁ − ‖L a‖²/324.

For a binary mask, low first writes a. One free count followed by the opposite write leaves the electric change −h²La and magnetic flux change −h Cᵀa. A further count gives −h²(2L − h²L²)a. The changes on high have opposite signs. Taking the indicated weighted difference and dividing by 2κnh² = 4n therefore gives exactly the commutator contrast. No physical implementation of an infinitesimal boost is assumed. Separate one-contact readings with all six receivers suffice by linearity to reconstruct any real profile.

## Could a different set of positions repair the result?

Write a = Sx with S the six oriented unit writes, R = SᵀLS and T = (LS)ᵀLS. The [pilot test](../../../../../row_26/catalogue_source/transfer/support/static/pilot/NOTE.md) fixes the six affected faces, including 79 outside the original aperture. Every incident face of each selected edge is included. For two counts only these faces contribute to the final six readouts. The separate test propagates on all 100 recorded faces.

Both forms kill the constant profile. Subtract the last weight from all six. On the five remaining coordinates every leading principal minor of T − (18/5)R and of 8R − T is positive. The [exact minors](readings.json) therefore give 5/9 < D₂/D₁ < 4/5 for each nonconstant profile. The calibrated second result falls short by more than 1/30. The uniform profile cannot calibrate the nonzero gap.

The exclusion also survives adding whole face terms with arbitrary fixed weights on the magnetic squares and the symmetric products of magnetic readings with CᵀE. Both preparations have zero magnetic mean and zero CᵀE of the mean, so these terms supply no linear difference. A common electric weight on the three legs of each original lower star is harmless too. Its linear term is proportional to the fixed outward sum at that centre and commutes with every field reading. Stock prices fixed throughout free evolution likewise contribute no response.

A full boost could weight individual star legs or parts of the mixed term differently, include propagation of matter or holder recoil, or need an allowance for work through a boundary. No surveyed spatial weights, mechanical impulse or isolated physical stress are supplied by the six observations. The clock gap is stored field work at fixed lower inventory. It does not determine the energy of a lower above vacancy.

Run from RER with the mounted archive and adjacent Collider. Omit the Collider argument for the deposited receipts.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.boost
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_boost"
d=model/candidate_laws/reciprocal_seam/openwave/row_02/enclosure/transport/transfer/boost
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Boost.lean")
~~~

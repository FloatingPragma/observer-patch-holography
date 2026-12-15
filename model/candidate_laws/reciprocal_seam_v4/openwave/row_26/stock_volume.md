# How soon does one missing neutral show up?

**After one visit a pair of homes can distinguish a vacancy from a neutral single in a joint stock comparison.** In one six-home example the two affected pair inventories each gain one bit. A volume formed from the same reports goes from zero to √3/4. The full charge reports remain indistinguishable throughout the first sweep.

[Calculation](stock_volume.py) · [Chart](stock_volume.json) · [Independent amplitude checks](test_stock_volume.py) · [Lower counts](member_correlation.md) · [Neutral controls](neutral_control.md)

## 2a · Record every stock

Use the [three closed trees](member_correlation.json), Level 202, radius 13,952, seed 2026120202, shot 0, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Each group uses the catalogue's canonical homes 0…5 with original strict pairs 01, 24, 35. These are group labels, separate from observer 0 of the slice. Re-enrol with the same five contacts, priorities, held exterior, supplied fields f=0 or −1 and registered visits as in [the pair test](member_correlation.md#the-reading).

Start with the sharp recorded lowers L and neutral uppers U. On other copies replace one U by a vacancy V, trying each in turn, or replace all three. Keep the fields unchanged. The replacements and continuing visits are simulated follow-ups. Read all six homes on fresh copies after the first layer and separately after a complete sweep. A layer counts one continuing entry including waits for each participant.

Each home measures charge and occupancy. Give each pair its unordered inventory LL, LU, LV, UU, UV or VV. The last is possible only with several vacancies. Report the Shannon entropy of each inventory in bits across copies. These three entropies need not add. Also encode each home answer as a unit indicator e. For each original pair (a,b) put

    z = (eₐ − eᵦ)/√2,     Gᵢⱼ = mean(zᵢ·zⱼ),     Vstock = √det G.

Use uncentred differences and all attempts. With only L and U, G equals the matrix of products of differences of lower indicators. Substituting V for **every** U merely permutes the indicator axes and the inventory names.

## Earliest example

In [4077605815](https://ldc.floatingpragma.ai/v4/?replay=collective&group=4077605815) the first visits are 02 and 45, initially UU and LL. Replace the U at 0 or 2. Now 02 exchanges U and V with probability exactly 1/2 because both have zero charge. The two possible inventories of pairs 01 and 24 are LU and LV in opposite order. One random bit is shared, giving entropies (1,1,0). The intact comparison gives (0,0,0).

At launch the three contrasts span at most two directions, so both determinants vanish. After one visit the changed G has diagonal ones and off-diagonals 1/2, 3/4, 3/4. Its determinant is 3/16. The intact matrix still has rank one. The change is detectable even with absolute error .005 on each entry of each empirical matrix. All entries have magnitude at most one and the six determinant terms each cost at most three times the entry error per arm. Direct inspection of occupancy at launch would of course identify the vacancy earlier.

The remaining three visits are simultaneous strict exchanges. Each independently reverses its contrast with probability p, the [sharp lower rate](../rest_reference/formation_cost.md) at one visit. Each off-diagonal is multiplied by b² with b=1−2p. The determinant increase over intact becomes 13b⁴/8−23b⁶/16, only 2.16 × 10⁻¹³ at field 0. The one-bit readings persist. Removing at 3 instead gives zero entropy on every pair throughout this sweep, yet its final determinant also increases.

## All six-home schedules in these two fields

A first sweep on a tree admits a short exact check. Cut each visited edge on paper. The net change of the three stock totals on one side identifies the exchanged labels, or a stay, since only that edge crosses and it is used once. Thus distinct changing histories never merge at a terminal word. Sum path probabilities with the [registered exchange](../../SPEC.md#the-local-comparison). This introduces no intermediate observation.

Even after one replacement the entire charge-word distribution stays the same. Conditional on a charge word, the chance a lower crosses the next edge is independent of whether the other endpoint holds U or V. A U–V exchange leaves charges unchanged. The same induction works for any fixed prefix. Thus the unordered inventory refines an unchanged lower count and its entropy can only increase or stay fixed relative to intact. This argument supplies no sign for a determinant by itself.

The [finite check](stock_volume.py) encloses the difference of determinants after one sweep by 128-bit interval arithmetic. Contract the three strict pairs. The two bridges meet either the same or opposite endpoints of the middle pair. Relabel pairs 01,23,45 for this enumeration, giving bridges 02 and either 04 or 14. Orientation reversals conjugate G by sign flips. Enumerate all five-edge orders, merging orders that agree at every home, since disjoint turns commute. Use all eight sharp lower layouts. On strict edges the field from L towards U is f or −f−3 according to the former double. On unlike bridges it is f from L towards U. For equal bridges include either orientation. Try every single removal.

| Middle pair | Orders | Comparisons | Smallest increase in det G | Largest |
| --- | ---: | ---: | ---: | ---: |
| Same endpoint | 24 | 14,976 | 3.80362 × 10⁻¹⁸ | .292969 |
| Opposite endpoints | 16 | 9,984 | 3.80362 × 10⁻¹⁸ | .281250 |

These counts are test settings, including orders outside the three observations. **Every single removal increases the proposed volume after the first sweep.** The smallest changes lie below ordinary sampling precision. The [tests](test_stock_volume.py) separately evolve the actual complex amplitudes on all three examples, both fields and all five preparations. At field 0 in 4078072624, Vstock rises from .591237 to .750245 on removing the U at 4. The three entropies go from (.810799,1.328909,.810799) to (.810799,2.108052,1.499849).

## 2b · Scope

The result concerns a volume of stock comparisons. Identifying it with proper volume needs independent range and clock records. The change can occur with no change in any first-sweep charge statistic. Neither the three marginal entropies nor this determinant identifies a regional fixed-volume entropy variation or rest mass. The one-use proof does not cover repeated sweeps or cycles.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.stock_volume"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_stock_volume"
~~~

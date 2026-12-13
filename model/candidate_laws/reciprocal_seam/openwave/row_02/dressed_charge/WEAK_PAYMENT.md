# Can the observers see a payment hidden by a shared store?

**Yes for two separately timed stores with calibrated field work.** A and H recover an imposed transfer of 1/12 on average, with simultaneous error below .000439 field units. The same charge records and the same test with both clocks running together also admit zero transfer. Transfers of opposite signs in equal numbers give zero mean but leave a detectable change in the second moment.

[Selector counts](weak_payment.json) · [Calculation](weak_payment.py) · [Signed exchanges and independent predictions](test_weak_payment.py) · [Finite identities](WeakStores.lean) · [Why the location test misses a shared store](WEAK_STORES.md)

## A support with a readable energy difference

Use replicas at footprint 79044661257994, blocks 1485 and 1486 of `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies the contacts and original stay on A–H, observers 1553752664 and 1553752688. The following comparisons are simulated. The two meters use separate prepared copies of [the static source](../../row_26/catalogue_source/transfer/support/static/NOTE.md). Their clocks are addressable independently. This is a supplied support experiment. It does not place two physical copies of the same network at A and H.

For either meter add 1553752000 to the following addresses. Two screened lowers stay at 916 and 924. The six donor–receiver pairs 919–917, 948–936, 1048–1051, 913–1042, 918–1049 and 927–926 exchange one colour and a vacancy each. Call the two orders low and high. The [pilot exposures](../../row_26/catalogue_source/transfer/support/static/pilot/NOTE.md) infer the six gains separately from electric and magnetic records. Their predicted work $q$ is 1/6. The [order comparison](../../row_26/catalogue_source/transfer/support/static/beat/NOTE.md) independently returns .166666666712 from its rounded phases at 0 and 18 records. Both use the declared field normalization. Reversing all six exchanges restores the initial marks.

A full exchange of the six pairs translates the field by a gradient. Its electric cross term vanishes by the enclosed charge, and it has zero pairing with all face circulations. Consequently a free wait of $n$ matched records on that meter gives high a factor $\exp(-inq/3)$ relative to low, even with common transverse motion. The two-level calculation uses the corresponding dressed orders. The test reconstructs all six signed writes, charge sums, face pairings and both work readings. Only the difference enters. Transfers use no calibrated particle mass.

## Compare the order of the service and the field wait

Start A's meter low and H's high. On the [balanced opening](../enclosure/transport/transfer/birth/README.md) keep both outcomes and both collar coins. Use a selector to apply the service before or after a metered wait. Keep the primary chamber parked during the wait and use the same charged service on both paths. No selector mark goes to that service. The settings are a wait on A alone, H alone or both. Each enabled meter uses the same $n$ local c3 and c6 records on both paths. Hold any disabled meter fixed. Recombine before recording the order. The shutter, coherent timing, control of the full reversals and absence of an extra timing record are apparatus assumptions.

For the untreated comparison both meters are spectators. For a payment control reverse both meters on the service, in either location and either time order. Also test a reversal on a fair independent bit, on collar coin one, in the opposite direction, and on an equal mixture of the two directions. The independent bit and initial orders have identical distributions on both paths. No turn is undone during the comparison. The operation at the selected service changes neither charged output probabilities nor the total of the two store energies.

If the early path has the outgoing meter energy during the wait and the late path has the incoming energy, their selector overlap at fixed terminal term is
$$
 Z_n=X+iY=\left\langle\exp\left(in\Delta E/3\right)\right\rangle .
$$
Here $\Delta E$ sums changes on the enabled meters. This follows by multiplying the two order amplitudes for each input weight. It applies to the prepared mixtures of low and high and these permutations. A coherent input in another energy basis requires its own derivation. With both clocks running $\Delta E=0$ on every term, so even a complete transfer is invisible.

With just one clock, the allowed changes are $-q,0,q$. At 18 records the phase magnitude for a full transfer is one radian. Thus
$$
 \langle\Delta E\rangle=q\,Y/\sin(1),\qquad
 \langle(\Delta E)^2\rangle/q^2=(1-X)/(1-\cos(1)).
$$
The second quantity is the probability of either direction. A change of sign between trials can erase the first quantity while leaving the second at one.

## H's records

The ranges span all four separate terms. The half-payment control uses a fair bit on every term. The coin control sorts the same mean payment into two distinguishable sets.

| Control | Mean work at H | Fraction transferred |
|---|---:|---:|
| Spectators | −.000121 to .000010 | 0 |
| Full transfer to A | −.166701 to −.166622 | .99981 to 1.00113 |
| Fair bit | −.083287 to −.083170 | .49984 to .50068 |
| Opposite direction | .166603 to .166706 | .99900 to 1.00096 |
| Both directions equally | −.000133 to .000084 | .99873 to 1.00047 |

For each case, clock choice and quadrature the selector reads $2^{24}$ independent simulated copies. All exits count. The estimates remain unclipped. For the $M=144$ conditional contrasts and smallest observed bin size $N$, Hoeffding's inequality gives simultaneous 99% error $\sqrt{2\log(2M/.01)/N}$. Multiplying by the two factors above gives errors below .000439 and .00482 respectively. These cover counting on the stated model, with the exact field calibration. The checks at 0, 1 and 7 records are calculated probabilities. Doubling the common gain keeps the charge words and changes the one-clock prediction. A different gap can match the 18-record phase while failing at one. A command phase proportional to every wait could mimic the payment unless the independent work records are checked.

## What this buys for the scale

For stores independently localized at measured baseline coordinates 0 and 1, the change in their energy moment divided by the baseline is H's work. The two-meter control supplies that assignment. The signed difference survives even though the total work vanishes. The [birth balance](../enclosure/transport/transfer/birth/README.md) would subtract that moment contribution from a calibrated advance together with the field change and all remaining support terms. The experiment measures imposed payments for these stores. It does not establish a placement for a spatially extended support, access to every service clock, the total momentum integral, or an intrinsic price of the arriving lower. The same limitation applies to a transfer returned before the clock window.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$p.weak_payment"
python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$p.test_weak_payment"
~~~

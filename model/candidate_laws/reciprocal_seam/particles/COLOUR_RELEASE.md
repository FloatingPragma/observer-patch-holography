# Does the bound colour preparation reach a second observer?

A triangular, colour-singlet source is dark to a complete three-stock receiver in an isolated pair of cells. Open the registered surrounding gateways, and all four tested Level 202 source preparations acquire a nonzero amplitude for a triangular three-stock outcome at the partner. This comparison supplies a concrete reason to test the actual multi-gateway wiring when identifying an excitation. [Two-cell reflection proof and detector counts](COLOUR_BINDING.md) · [Executed multi-gateway experiment](colour_release.py) · [Six source receipts](colour-release.json)

The emitter occupies the lexicographically first triangular face whose three ports are outside the source’s registered gateways. It prepares the antisymmetric red–green–blue singlet there, with all other ports vacant. Every exchange and contrast has its previous uniform intensity. The detector is the actual booked partner. In a single acquisition it reads its occupied port addresses, accepts any three stocks, and separately scores a triangular arrangement. Total colour is conserved by the evolution. A received complete triple has the same singlet colour. The comparator does not establish a continuous bound trajectory between emission and reception. These are controlled releases on archived geometries.

## A finite test of whether transmission is allowed

For each receiver triple $R$ and a source face $F$, test the integers $\langle R|(2H)^j|F\rangle$ in the occupied-address basis. A diagonal transition contributes seventeen times the number of occupied–vacant bonds plus twice the number of internally occupied edges. An outward hop contributes the negative sorting sign of the new three addresses. The calculation retains every walk able to reach any three partner ports within twenty factors. The sum of the remaining minimum graph distances to that partner bounds the number of hops, making the pruning exact. A nonzero coefficient proves that the continuous unitary transition is nonzero at some exposures. The index $j$ counts factors in a Taylor coefficient. Physical first-arrival time requires a receiver reading and a clock.

| Open collar | Four Level 202 preparations | Two Level 13 preparations |
|---|---|---|
| 48 ports | First nonzero three-stock term at order 13. Every triangular target has zero through order 20. | All three-stock target coefficients vanish through order 20. |
| 120 ports | First nonzero three-stock term at 13 and first triangular term at 15. | All three-stock target coefficients vanish through order 20. |
| 228 ports | Same first two orders as at 120 ports. | All three-stock target coefficients vanish through order 20. |

For Level 202 source 1,431,127,786, the first triangular witness is partner 1,431,127,797, ports 2, 3 and 4. At order 15 its exact integer matrix element is −1,308,557,320. The selected source faces and local port orientations differ between fixtures. The six results cannot establish a law of variation with sphere size.

## Clocked port acquisitions

One source on each board was selected for time-dependent propagation at 48 and 120 ports. The three-stock spaces contain 17,296 and 280,840 occupied-address triples. On the 120-port Level 202 fixture at exposure 16, the probability that the partner holds all three stocks is $3.821\times10^{-13}$. The triangular part is $1.490\times10^{-15}$. Both yielded zero in $2^{30}$ simulated trials. An empty emitter predicts zero three-stock counts at every time because the charge-preserving swaps and contrast cannot create any stock.

A longer, separately seeded release followed the same 120-port Level 202 fixture through exposures 32, 64, 128, 256 and 512. At 512 the partner recorded **three complete three-stock arrivals in 1,073,741,824 simulated preparations**. All three were on nontriangular port sets. The predicted complete-arrival probability was $2.1331\times10^{-9}$ and the triangular-arrival probability was $2.3273\times10^{-12}$. Each earlier panel recorded zero. This is a count of the original three stocks reaching the same receiving cell. The regional energy was measured in separate preparations. Tracking a continuously bound packet requires a further comparison.

We propagated the full three-stock operator on those apertures with a Chebyshev expansion. Its spectrum lies in $[72,162]$ because every three-stock configuration has at least nine boundary links and the energy on an incident load-one link is bounded by nine. For a scaled half-width $z=45t$, the omitted amplitude norm at truncation order $K$ is bounded by $2\exp(z\sinh\eta-(K+1)\eta)/(1-e^{-\eta})$, with $\eta=\operatorname{arcosh}((K+1)/z)$. Each receipt supplies the truncation bound. It bounds the exact series tail. Ordinary floating-point roundoff is separate. An independent matrix exponential checks every 48-port receiver amplitude at the first exposure. The probabilities seed aggregate multinomial draws at each receiver.

Run from the RER root with the sibling collider checkout, NumPy and SciPy.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.colour_release --verify
```

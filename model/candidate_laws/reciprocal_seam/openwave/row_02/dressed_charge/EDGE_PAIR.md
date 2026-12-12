# Can two receivers double the charging signal?

**Two 45-site devices give 1.905 to 2.082 times the single reading.** Changing one length to 49 gives 0.966 to 1.055. Shortening it to 41 gives 79.05 to 85.17. Both arms still receive a unit negative charge.

[Joint counter](edge_pair.py) · [Independent propagation test](test_edge_pair.py) · [Source and storage](EDGE_CAMERA.md) · [Single-device spectrum](CHARGED_EDGE.md)

## Which records are compared?

Use replicas of the row9 and face cameras at owner offsets 1569296118 and 1597173462 in the Level 202 radius 3000 release `20261203-electric-seams-v1`, run manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Check the camera hashes, address origin, material and journal identity. The two sets of participating owners, including the endpoints of every incident seam and each neutral clock, are disjoint. The controllers close the lateral contacts. Factorization follows from these shutters and the absence of other couplings in this experiment. The archive supplies neither the shutters nor the two-clock records.

Prepare each lower in its store. Supply the two control bits in $(|EE\rangle+|LL\rangle)/\sqrt2$ for early or late transfer. Each receiver controls only its own loading, with the [matched electric costs](EDGE_CAMERA.md) for waiting while the other alternative loads. Keep every launched outcome. Both clocks count the same number of exposure records by prior agreement. The observers pair results by trial identifier, with no assumption of simultaneous events or a universal clock.

The product of two local $X$ scores reads the real part of the overlap of the early arm with the late reference. Replacing the second $X$ by $-Y$ reads its imaginary part, with $E$ the zero bit. At delay $d$ the overlap is
$$
\langle 0,0|(U_A\otimes U_B)^d|0,0\rangle
=\sum_{i,j}p_i q_j \exp[-i(g_i+h_j)d],
$$
where $p_i,q_j$ are entrance probabilities. Use the same two independent uniform waits from 0 to 4095 at both receivers, then the agreed extra delay. Average **after** forming the product. Multiplying separately averaged scores gives a different answer even on the small [matrix test](test_edge_pair.py).

Each ground phase is positive and below $1/36$. Every other sum is between $1/36$ and 2, so the two waits suppress their combined amplitude below $(73/4096)^2$. The [single-charge decoder](edge_clock.py) therefore applies unchanged. Its simultaneous 99% count allowance covers up to sixteen panels, including all five here as one experiment. The simulations use seeds 2026120310 through 2026120314 and $2^{22}$ independent signs per quadrature. The maximum extra delay is $2^{75}$ comparisons. The generator propagates the full spectrum at high precision. The decoder sees only the counts. A separate exact inverse-trace bracket checks each inferred interval after decoding.

| row9 | face | Radians per comparison, in units of $10^{-23}$ |
| ---: | ---: | ---: |
| 45 | — | 3.8730 to 3.9737 |
| — | 45 | 3.8726 to 3.9734 |
| 45 | 45 | 7.5710 to 8.0620 |
| 49 | 45 | 3.8399 to 4.0857 |
| 41 | 45 | 314.14 to 329.86 |

Doubling the row9 interval predicts 7.7460 to 7.9473 in these units. The joint counts admit that prediction only at matched lengths among the tested pairs. The two-copy check uses a supplied coherent control and a product evolution, so exact energy additivity is built into this case. It cannot establish a common free-particle rest energy. Each branch retains the same inventory, including the parked charges.

Run the [reproduction commands](README.md#reproduction) to emit all positive counts in panel order.

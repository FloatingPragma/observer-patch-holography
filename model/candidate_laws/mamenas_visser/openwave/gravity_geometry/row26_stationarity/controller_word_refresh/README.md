# Export and erase the same recorded comparison words

The 1,000-sweep level-202 centre supplies 30,000 internal eight-bit comparison words. The other owners in the held 48-sweep archive supply 587,520 additional words. The centre transcript is the authenticated native replay and the held archive's centre slice agrees over their common 48 sweeps. These comparisons use every enrolled word, including idle turns. [Design](DESIGN.md) · [Full word and work records](records.json.gz)

The recorded negative count fixes the registered turn. Counts four through eight give the same turn at every native internal seam. Within a fixed count, independently sampled comparison positions have equal probabilities conditional on the prepared local rates. The archived frequencies are consistent with that conditional law in all observed count classes. There are \(\binom{8}{n}\) positional records at count \(n\). The table uses the native count frequencies, with the held owners kept separate from the centre.

| Source records | Conditional word uncertainty with full count, nats | Extra count uncertainty with saturated turn setting, nats |
| --- | ---: | ---: |
| Centre, sweeps 1–500 | 3.17141 | 0.42493 |
| Centre, sweeps 501–1000 | 3.17504 | 0.42481 |
| Held other owners | 3.40335 | 0.56387 |

For every possible byte, a degenerate exchange can blank one working register and preserve the complete word in a fresh scratch register, with zero work and exact reversal. Keeping this outgoing record is essential to that completion.

The other supplied instrument retains only the full negative count and resets the positional register in contact with a bath. Two independent energy gaps and thermal populations calibrate each station's inverse temperature. At each of 1,024 strokes, the high slots rise by one measured pulse, and the observer records every blank and nonblank transition. The final quench restores the register Hamiltonian with every remaining nonblank outcome counted. Exact signed work plus measured heat into the memory is zero over the complete cycle. Maximum residual nonblank frequency is **0.000001707**. [Finite exchange and stroke-balance proofs](WordRefresh.lean)

| Source records | Station A mean work per word | Station B mean work per word |
| --- | ---: | ---: |
| Centre, sweeps 1–500 | 3.63279 | 2.82738 |
| Centre, sweeps 501–1000 | 3.63695 | 2.83060 |
| Held other owners | 3.89827 | 3.03395 |

Work is in chart energy units. The independently calibrated inverse temperatures enclose 0.875 and 1.125. The mean work agrees with the finite compression forecast and, after temperature conversion and the bounded finite correction, the conditional word uncertainty. To bound that correction, the integral of the Gibbs occupation from zero to the final pulse height is the conditional free-energy change. The decreasing occupation bounds the forward Riemann-sum error by one pulse. The omitted tail and measured last quench give the rest of the error, below 0.01957 chart units per word. The work estimates use all 134,217,728 original starts per memory class at each station.

These measurements distinguish reversible record export from thermal erasure on the identical native word law. They do not identify a native refresh reservoir. OW-26 remains Open pending an energy ledger on the controller's actual refresh and an independently ranged proper strain on that preparation.

From the repository root:

```sh
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row26_stationarity.controller_word_refresh
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row26_stationarity/controller_word_refresh/WordRefresh.lean)
```

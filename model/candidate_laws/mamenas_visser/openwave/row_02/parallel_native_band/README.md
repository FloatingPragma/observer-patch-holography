# A common public tape for two native handoffs

On both archived gateway releases, a single mark crosses **two native layers** while the simulated observers retain the two signs at each level and only the collective layer result. The complete tape has the same law for the two Fourier preparations, both quadrature superpositions and both localized inputs. The held exit also retains its spatial contrast at the new ports. Leaving the original clear destinations in their archival orientations makes the tape distinguish the input lanes. [Design](DESIGN.md) · [Raw records](records.json.gz) · [Independent decoder](verify.py)

The two releases are the same intact level-12 and level-13 sources used for optical recoil. The selected peer-cell paths are **1 → 8 → 3 and 5 → 11 → 10** at level 12, and **0 → 10 → 6 and 1 → 9 → 3** at level 13. They use actual archived clear destination ports. The vacant origin holds the clear stock carried by the original exit. Both stations keep all 46 gateway histories for each launch phase. The two-direction supplied ranging instrument records 1,024 authenticated returns across the two donors and stations, with no wrong or cut returns. [Archived sources and optical receiver](../gateway_optical/README.md) · [Ranging instrument](../gateway_native_parity/measure.py)

| Observer comparison | Simultaneous 99% record bound |
| --- | ---: |
| First move, per original gateway arrival | [0.49769, 0.50246] |
| Both moves, per original gateway arrival | [0.24781, 0.25214] |
| Held exit X contrast after both moves, level 12 | [0.94369, 0.95765] |
| Held exit X contrast after both moves, level 13 | [0.94749, 0.96108] |
| Absolute X or Y after copying the terminal lane, pooled over successful tapes | Below 0.01367 |
| Difference in a first sign rate for localized inputs, original unrotated clear stocks | Above 0.19036 at both levels |

The six calibrated preparation tests have a signed response above **0.99342** on their selected axis at all three stops. The held return agrees with its independently counted input also when conditioning on each resolved tape. Across all prep pairs, stops and gateway histories the largest 99% upper bound on the difference in any single public tape bin is **0.001076 per original start**. The exact tensor calculation separately gives equality of those complete probabilities. The acquisition includes two independently seeded stations with $2^{26}$ original starts per bank, and the independent decoder reconstructs more than two million scalar checks. [Acquisition](measure.py) · [Count reconstruction](verify.py)

## Why the shared tape preserves the band

On a mark and clear pair, the exchanged and original occupations are orthogonal. Either sharp sign has weight one half and its moving part has weight one quarter. On a vacant lane the first target clear is reoriented to be orthogonal to the actual clear at the origin. Its two exchange signs then have the same weights as on the occupied lane. After the first sign, the travelled clear register of a vacant lane is supported on the span of the two turned orthogonal stocks. The other clear target is placed in the complementary line using the posted first sign alone. The independent clear standards bound the squared overlaps after reorientation by **0.001083**. The same halving rule therefore applies at the second layer on both lanes. All self-postings here use independent fixed pure standards. [Full native pair and layer calculation](transport.py) · [Finite weight identities](ParallelBand.lean)

For a complete tape the two output alternatives have orthogonal mark locations. Each map on the unknown marked orbital is a known native frame isometry times the same scalar magnitude, with the clear witnesses retained. The Gram matrix of the full branch map is that scalar weight times the identity on the coherent input span. This establishes the common tape for arbitrary superpositions in the span and for an idle reference. The declared terminal joint reader compares the two normalized isometries on the full output. The clear registers can carry information and are included in that reader. A separate lane copy makes the compared alternatives orthogonal to the unused copy and erases the fringe. [Finite superposition identity](ParallelBand.lean) · [General record-phase cancellation](../BranchPhase.lean)

This discharges the shared-public-record and coherent transport premises on this two-layer, scheduled branch with supplied clear preparation and a coarse layer receiver. The recovered two-slot Fourier values label the coherent aperture. Attaching them to independently measured longitudinal momenta and a repeatable free-clock law remains open. **OW-02 remains Partial.** [Guide recoil reference](../gateway_optical/README.md) · [Finite mass-shell implication](../charged_recoil/ChargedRecoil.lean)

Replay from the research repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.parallel_native_band.measure
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.parallel_native_band.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/parallel_native_band/ParallelBand.lean)
~~~

# A material clock that cannot turn on the level-202 sphere

**At level 202, face 0 slot 1 meets face 3 slot 2. Both laboratories receive antipodal native ports, 1 and 2.** At zero load their clock hands, prepared in either sharp triplet sector, have zero probability of leaving their initial orientation on a booked service. An observer waiting for a first material turn at every gateway can therefore wait forever, even though the laboratories continue to record random comparison signs. The existence of this counterexample is deterministic. Level 202 denotes 202 spherical midpoint refinements of the icosahedron. [Registered controls](DESIGN.md) · [Addresses, score bounds and active controls](results.json)

## Which comparison forces the conclusion?

A face number specifies a root triangle and a sequence of base-four child digits. The all-zero address and its reciprocal central child give the short witness above. Construct both centers and their three neighboring centers from outward-oriented unit triangles using normalized geodesic midpoints. Express each unit center-to-neighbor chord in the specified local frame. The horizontal frame axis is proportional to the reference axis crossed with the center. The constructor chooses the x reference when the center has \(|n_z|>0.9\) and z otherwise. Score the three outgoing chords against the twelve regular port directions. The distinct-port assignment maximizes the sum of these three scores. Its full chord retains the radial component \(-|q-n|/2\), which resolves some ports with identical tangent projections. [Angular constructor](reference/bigboard.py.txt) · [Frame, scoring and port order](reference/boards.py.txt) · [Formation geometry](../../../../../../../model/experiments/mamenas_visser_formation/geometry.py)

The certificate encloses every arithmetic operation on a 1,152-bit dyadic grid with outward rounding. At both ends of the short witness, of the 1,320 injective triples, each that changes the chosen slot trails a winning assignment by at least 1/4. The same bound holds at both ends of the first randomly enrolled gateway, where slot 1 meets slot 1 and the ports are 0 and 3. Face 0 slot 2 has nonantipodal ports 10 and 8. The first randomly enrolled nonantipodal control has ports 8 and 10 with a score gap of at least \(2^{-204}\) on each side. A second implementation checks all 216 individual scores on these three detailed gateways with 215-digit decimal arithmetic. [Interval calculation](check.py) · [Independent score calculation](independent.py)

In each sharp sector, antipodal ports have generators \(D,-D\). Their sum and commutator vanish. The booked service acts as the identity for every reachable contrast, so a faithful material clock always times out on this gateway. The all-gates stopping rule requires departure here too. This implication assumes the specified common generator frame, zero load, sector preparation and readout. A nonantipodal pair admits a driven response for suitable hands and contrasts. [Native candidate](../../../../candidate.py) · [Clock preparation and comparison law](../survey_clocks/PROOF.md) · [Six finite implications](Level202.lean) · [Material clock theorem](../survey_clocks/SurveyClocks.lean)

## How frequent is this obstruction?

The prospective address ledger contains 33 fresh 52-byte operating-system random draws. Rejection sampling retained the first 32 valid addresses, with replacement. Under independent uniform source bits, each oriented slot has equal probability. Each edge has exactly two reciprocal ends, so folding the orientations gives a uniform edge sample. Every address was scored. Of the 32 held gateways, **21 are silent, 11 nonantipodal and zero unresolved**. Treating every unresolved outcome as non-silent, inversion of the exact binomial tail at 1% brackets the one-sided 99% lower limit between 0.43609895 and 0.43609896. This sampling statement applies to the fraction of counted edges. A proper-area claim needs physical area weights. [Unfiltered random ledger](addresses.json) · [Sampling procedure](draw.py) · [Exact integer binomial tails](results.json)

For the independent prepared stocks with equal prior odds used by the two laboratories, the count of negative signs at a silent gateway in 256 comparisons has binomial probability parameter 1/3 or 1/2 according to their preparation. Retaining those signs gives 0.6841403241982980–0.6841403241982981 nats per silent gateway. With three shared slots per triangle, the conservative 99% sampling lower bound for this complete record is **0.4475293155533060 nats per triangle**. The information adds under the independent-gateway preparation. Interpreting it as the entropy price of a physical horizon requires this preparation, its area identification and the stated timeout rule. The sky fit requires 0.37454–0.39467 on that identification. The latter is a separate 95% posterior interval. [Clock calibration, sky reduction and scope](../survey_clocks/README.md)

## Calibration and replay

At six archived levels (0, 1, 2, 6, 12 and 13), the prefixes of all 38 addresses and controls supplied 456 endpoint comparisons. There were 440 strict matches and 16 ambiguous port sets containing the archived port. Every archived endpoint was compatible. Counts include shared prefixes. At the first level-202 held address, rounding the cell center and its three neighbors to binary64 makes all four identical. The literal constructor also uses limited-width indices, an absolute normalization floor and float32 scores. This study evaluates the proper angular construction at level 202 locally. The formation archive supplies the comparison geometry and native generator convention. Physical expansion or selection of a level-202 horizon requires further observer evidence. [All calibration comparisons](calibration.json) · [Archive bytes and source fingerprints](inputs.json) · [Topology reader](../../../../../../../model/experiments/mamenas_visser_formation/reader.py)

Run the two offline checks from this directory. The first recomputes all addresses, the calibration and information bounds. The optional third command re-reads the mounted primary archive, or accepts an alternate directory via `--archive`. [Acquisition](survey_inputs.py) · [Verification receipt](verification.json)

~~~sh
python3 -I -B check.py
python3 -I -B independent.py
../../../../../../../.venv/bin/python -B survey_inputs.py
~~~

From the root of the RER checkout, compile the finite implications with its pinned toolchain.

~~~sh
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row28_level/level202_gateway/Level202.lean)
~~~

The complete geometric sources are included by content hash. In the sibling simulator checkout, `boards.py` was tracked and `bigboard.py` was untracked at HEAD `05f035ef035126ebdb7a8a32f72595539cc30d8a`. The bundled text fixes both versions; the offline replay checks them on every run. [Angular source bindings](source_rules.py) · [Full archived-file readback receipts](../../row27_metric/source_rays/verification.json)

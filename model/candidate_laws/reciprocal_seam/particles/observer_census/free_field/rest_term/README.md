# Can the observers distinguish a rest term from spatial variation?

On every one of the 2,336 faces of the [paired circulation detector](../README.md), calibrated receivers in the simulation find **a = 1/9 and μ = 0**. This answers a question about the source-free field equation on this instrument. A mass or rest energy for an individual particle remains unknown. In particular, a localized oscillation can have a nonzero frequency at zero μ.

[Design](DESIGN.md) · [Per-pair readings](readings.json) · [Overlaps](counts.json) · [Flat calibration](FLAT.md) · [Independent 27-face instrument](../../free_modes/rest_term/README.md) · [Explore a measurement](https://ldc.floatingpragma.ai/catalogue.html#rest/all/38077-38078)

## What the neighbours compare

Each enrolled neighbour reads the sign opposite its peer. Orient those readings around a face and add them to obtain its circulation t in thirds of e. The two copies check the seam. A face sum requires collaboration. There is no receipt that observer 0 received every sum. At three appointments compare

    D = 2 t₁(f) − t₀(f) − t₂(f)
    S = Σ_g w_fg (t₁(f)/A_f − t₁(g)/A_g)
    D = a S + μ t₁(f).

Here A is the corner count divided by six, and w counts shared nonbridge seams. The last equation defines the two-parameter test. A and the alignment of local record counts are the declared [c2 and c3](../../../../SPEC.md#declared-construction) applied conditionally to this chart. The [finite field comparison](../../../../openwave/row_02/field_mass/README.md) motivates separating the spatial and intrinsic terms. These tests assume a common linear law on the preparations compared, with no further current or enrollment change. They have no independent conversion to energy or laboratory seconds.

Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The **archived** observations are the opening sharp transfers. Match the incoming fields and take zero initial magnetic difference. All later readings here are **simulated** with the pinned Collider. Both neighbour rings were complete for all 1,189 pairs. The first step needs the openings incident on the central faces and their neighbours to return all middle readings. The second central reading can then be computed exactly. Information outside the second ring cannot enter it. Longer traces use the [closed projected recurrence](../README.md), which cancels the exterior. No analogous claim holds for arbitrary late readings at individual contacts.

| Shot 0 projection | Two independent local equations | One | None |
| --- | ---: | ---: | ---: |
| Nonzero | 230 | 3 | 0 |
| Zero | 0 | 820 | 136 |

The two equations above use separate central face histories, including their neighbours. In the three active exceptions (10341707–10341708, 14432201–14432202 and 14674955–14674956), these fail to separate a and μ. A projected oscillation on its own always gives just aλ + μ. Indeed a = (λ−1)/(9λ) and μ = 1/9 reproduce the entire trace for that λ. We checked both explanations on all 8,455 successive triples from 1,691 local witness shots, including 1,165 triples of the nonzero archived projections continued in simulation.

**Additional preparations.** Launch a magnetic pulse on the centre and, separately, a uniform pulse on the centre plus neighbours. Each face now supplies two independent equations. The inferred coefficients predict a held neighbour pulse. Changing the step from 1/3 to 1/4 gives a = 1/16 and μ = 0. An independent [flat comparison](FLAT.md) directly sets S to zero and recovers a planted positive term on every face. Treating the areas as equal gives a false positive on every flat comparison. See the same note for the error budgets. The stored simulations use exact fractions.

## What counts as one signal?

| What is counted | Number |
| --- | ---: |
| Eligible pairs, including silent openings | 1,189 |
| Independent spatial directions | 1,175 |
| Pairs with nonzero opening | 233 |
| Rank of those nonzero comparison rows | 232 |
| Groups sharing faces with at least one nonzero response | 227 |
| Distinct normalized histories through six steps on nonzero openings | 2 |

Group two comparisons if they share a face, taking transitive closure. The 1,161 groups are single pairs or complete triples. Within a triple two weighted differences span all three comparisons. The [support proof](../README.md) gives independence across groups. The active groups consist of 222 isolated pairs and five triples. One triple fires on all three comparisons. Each other active triple fires on two.

For example the transfer between offsets 1458965640 and 1458965688 contributes to [7729378–7729391](https://ldc.floatingpragma.ai/catalogue.html#pairs/all/7729378-7729391/0) and 7729378–7729392. Both give +3 and 7729391–7729392 gives zero. Of 251 distinct nonzero strict contacts on the supports, eight enter two sums. A single contact accounts for 221 active sums and two contribute to each of the other 12. Seven further pairs have two contributions that cancel. These are counts of records and linear combinations. Neither an occupation number nor a count of particles can be inferred.

## Which preparation reaches a new receiver?

A unit magnetic pulse on the first face gives a response in both outward rings in every patch. For this test both owners of the receiving contact must lie outside the two source boundaries and have no strict repair. There are 37,894 nonzero second-step readings and 86,914 third-step readings, counting occurrences across experiments. Before the first allowed arrival the eligible contacts read zero. At the leading edge the contribution from a nearer magnetic reading is h²/A of the receiving face per shared seam. Take h times the difference of the resulting face readings across the receiver. This calculation independently reproduces all reported leading signs and values. A blank stays blank, reversal reverses the readings, and balancing the two face pulses confines the oscillation.

A different comparison uses all 240 pairs containing a nonzero sharp transfer. In each, a second sharp draw changes just one such transfer inside the first-step dependencies of a receiver with two different, nonparticipating owners. Other draws outside that dependency set can change. The receiver distinguishes the preparations in every test. On faces 38077–38078 the +3 at offsets 1360103518 → 1360103513 vanishes in shot 5. The receiver at 1360103510 → 1360103516 changes from −1/12 to zero.

A pulse that travels and a balanced mode that stays confined are distinct preparations. The tests establish neither transport of the confined excitation nor a photon. The [smaller instrument](../../free_modes/photon/README.md) gives an explicit alternative preparation producing identical changes.

## Reproduce

Use Python 3.12, NumPy, Node 22+, the mounted observations and a sibling Collider checkout. From this directory run

```sh
python3 -B measure.py --verify
python3 -B flat.py --verify
python3 -B count.py --verify
```

To rebuild the two-ring input first run `python3 -B extract.py --scratch "$(mktemp -d)" --verify` with a C++17 compiler and several GB of scratch space. The other commands can use the included inputs. The [patches](patches.json.gz) and [acquisitions](records.json.gz) are gzip-compressed JSON in [pair order](../pairs.json). Digests of both uncompressed streams are in the summary. Each patch starts with the two support faces. The arrays left and right index ids locally, with −1 only at an omitted exterior face. Each tap lists the two offset, slot, port triples, two flags for participation in a strict repair and the strict flag for this contact. The arrays e and before give the oriented sharp change and initial charge of its first owner. In the acquisitions, sharp refers to zero-based seam indices, remote lists a seam index, appointment and change, and shots gives the sharp draw index and projected readings. The opening and pulse samples retain the two central readings before and after, and the central and first-ring readings in between.

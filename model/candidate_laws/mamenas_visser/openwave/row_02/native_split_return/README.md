# Two recorded returns for the OW-02 loading comparison

Both level-13 archive owners 185 and 1642 recorded a single marked port, port 1. The previous electric calculation assigned both unit deficits to 185/11. Its archived sector word has that port clear. In a comparison against isotropic references for the two sectors, the antisymmetric rates (p_0,p_1) give the marker occupation (q=1/2+3(p_0-p_1)). The simulated observers resolve clear and marked preparations within 0.000033 occupation units. A local projector gives (0\le q\le1) on every preparation, so even an independently prepared occupied baseline has room for just one unit deficit at that address. This closes the test of the common one-port realization for this particular charge meter. A collective charge assignment has a different premise. [Design](DESIGN.md) · [Finite proof](NativeSplitReturn.lean)

The 78 enrolled owners have 77 reciprocal gateways. Twenty-four of those gateway pairs have both endpoints marked in the untouched archive, including 166/3 and 172/0. A marked arrival into a clear receiver, with all other occupations held fixed, cannot cross those cuts. To test the proposed alternative, the observers stage two occupied return ports and clear receivers along the scheduled path, protecting the two stationary source dispositions. The loaded endpoints are fixed to the positions selected by the archived source and references. The ordinary delivered stock gives no change of address. With the full comparison output retained, each mixed-sector input gives the four sign and stay-or-move outcomes with probability (1/4). The calculation checks both mixed-sector orientations on each encountered contact and all nine registered eight-shot turns, including arbitrary coherent input inside each orientation. Every stopped contact is recorded. In the split active-pair preparation, recorded arrivals at both archived source addresses are 247,460 and 247,430 of 262,144 starts in the two seeded stations, with the complete A-stopped and B-stopped counts retained. The two departed marks leave two separate deficits relative to the prepared return stock. [Gateway enrollment](../compensator_field/gateways.json) · [Observer counts](records.json.gz)

## Work on the same return addresses

On the same registered incidence, the commissioned field comparison records signed electric coordinates for each single load. The observers use their scalar product to predict the electric part of the connected terminal work. They independently compare the signed midpoint work over the actual route with and without the first load. The equations apply to all nine placements. This table gives the active pair in chart energy units. Each terminal and midpoint reading has simultaneous 99% counting radius below 0.005591.

| Return for A and B | Electric forecast | Terminal A | Terminal B | Midpoint A | Midpoint B |
| --- | ---: | ---: | ---: | ---: | ---: |
| Split, 185/11 and 185/10 | 0.116667 | 0.116619 | 0.116574 | 0.116688 | 0.116166 |
| Reversed, 185/10 and 185/11 | 0.100000 | 0.100111 | 0.100460 | 0.100005 | 0.099522 |
| Local, 185/11 and 1642/11 | 0 | −0.000076 | −0.000039 | 0.000018 | −0.001871 |

The paired-only control adds a quarter-unit signed circulation along the internal triangle through 185/0, 185/1 and 185/5. It leaves every vertex divergence and prior transport record unchanged. The finite proof gives an exact extra (3/32=0.09375) in terminal electric work when the initial field is a gradient. In the split active preparation the separate work readers record 0.093993 and 0.093924, within 0.002796 of those reported values at simultaneous 99% coverage. The signed three-contact reader independently sees a field change of 0.749996 and 0.750001 around the triangle with radius below 0.000066. The two field completions agree on the charge and arrival records and disagree on the measured work.

**What this establishes for OW-02.** The retained operation can write the two independent return deficits on a prepared route, and the old one-port electric value cannot be reused for that operation. To close the remaining physical premise, measure the signed field on the same freely returned source and determine its circulation or establish its gradient property on the complete measured domain. Compare that measurement with independent midpoint work and the terminal work of the preparation and its apparatus on the same four load lots. The existing one-anchor calculation can use that completed ledger. The data here qualify the return, bound the staged electric term, and leave the native full-work premise open.

## Replay

From the repository root, using the formation experiment's Python dependencies:

```sh
python -m model.candidate_laws.mamenas_visser.openwave.row_02.native_split_return
```

Supply `--archive PATH` to verify the raw internal words and reciprocal gateway records directly against `mamenas-visser-formation-20261129` on the formation disk. The retained and electric banks are reproducible simulated detector draws. The USB supplies the sparse archived enrollment, sector words and gateway records. To check the exact implications, run the following from `Lean/`.

```sh
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/native_split_return/NativeSplitReturn.lean
```

# Two-sweep formation records on level 14

A selected cell’s sector readings, booking signs and paired detector clicks can be generated from its address and a small neighborhood. The replay matched all **7,075 bytes** of 283 level-12 and level-13 records on My Passport. It generated **143** level-14 records from the protocol and source seed, including three singly marked cells. Level 14 has 5,368,709,120 cells. Each sampled record required the first internal sweep on at most ten cells and gateway scoring from at most 19 triangle centers. Every sampled gateway passed the distinct-port and numerical checks. [Replay](../../../../../experiments/mamenas_visser_formation/local.py) · [Receipt](results.json)

| Level | Cells on sphere | Selected records | Bytes matched against USB |
| --- | ---: | ---: | ---: |
| 12 | 335,544,320 | 141 | 3,525 |
| 13 | 1,342,177,280 | 142 | 3,550 |
| 14 | 5,368,709,120 | 143 | — |

Each external sweep pairs distinct physical ports. Its four visits change the two endpoints of a gateway. A separate gateway on the same cell acts on a different port. A target’s last external records therefore read the second internal outputs of the target and its three neighbors. Those internal outputs in turn read first-sweep gateway exchanges extending at most one more hop. The cubic cell graph gives at most \(1+3+6=10\) cells for the dynamics. Scoring their local gateway choices can require neighbors one hop farther out, giving a bound of \(1+3+6+12=22\) triangle centers. Each center comes from a single chain of triangle subdivisions. The replay recovers every random booking and detector draw from its seed, address and tag. [Formation protocol and file layout](../../../../../experiments/mamenas_visser_formation/README.md)

The sample includes seven addresses in each of the 20 root faces at each level. The archive checks also include one level-12 and two level-13 anchors used in earlier observer experiments. At level 14 the extra addresses are the first singly marked cells in three fixed 8,192-address windows starting at 0, \(2^{32}\), and 8,192 cells from the end. There are 28, 22 and 33 such words in those respective windows. Their recorded marked ports are 11, 2 and 9. The receipt retains all five byte fields for these sources. These three window counts refer to the declared source preparation in those windows.

For a charged-lepton decay test, the reproduced signs and clicks supply a native local preparation. The subsequent parent, daughter and neutral-product comparisons need their own finite measurement domain. A specified circuit can use the backwards dependency region of those readings. A continuous flight needs a bound on the effect of omitted contacts. A whole-sphere spectrum or population claim needs separate evidence. [Current cold decay graph](../decay_graph/README.md)

Run from the RER root. The simulator path can also point to `sim` extracted from the USB source bundle. The USB is read only.

```sh
DATA='/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'
SIM=../oph-model-sim
.venv/bin/python -m model.experiments.mamenas_visser_formation.local "$DATA" 12 4194413 --spread --sim "$SIM" --compare-archive
.venv/bin/python -m model.experiments.mamenas_visser_formation.local "$DATA" 13 31807 16777454 --spread --sim "$SIM" --compare-archive
.venv/bin/python -m model.experiments.mamenas_visser_formation.local "$DATA" 14 122 4294968208 5368701007 --spread --sim "$SIM"
```

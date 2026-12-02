# Which elementary particles do the objects of frame transport resemble?

The search runs over every object the law has: the contents of one observer, the writes that change a content, the deviations of the registered load of a cell, and the contents that remain on the spherical federations once repair is complete. All 17 species identifications remain open. The contents of one observer carry the labels of one generation of quark and lepton fields, block by block. The law has one copy of them, no preferred weak direction, and no object that travels between observers with the labels of a gauge boson. [Study](study.py) · [Receipt](results.json) · [Frame transport scorecard](../SCORECARD.md#standard-model-particle-identifications)

## What the search establishes in each group

| Group | Result of the search | What would distinguish a particle |
| --- | --- | --- |
| Quarks and antiquarks | Six blocks of contents are colour triplets or antitriplets. Their weak multiplets and hypercharges are those of Q, u_R, d_R and their conjugates. Every write keeps the class sum modulo six. | A second and a third copy with their own production or decay records. A weak direction that separates the two components of Q. Colour-singlet scattering of contents that travel. |
| Charged leptons | The block with three +2 loads has the labels of e_R, the block with three +2 loads and one −3 load those of L, and the block with two −3 loads those of the conjugate of e_R. | A weak direction that separates the charged from the neutral component of L. The sign −1 under a full turn on the singlet. Two further copies. |
| Active neutrinos | The neutral component of L is one of the two states of the block with the labels of L. The empty and the full content are neutral singlets. | Production and detection tagged by an identified charged lepton, and a comparison across distances. |
| Gauge bosons | The eight deviations of the registered load in the bands 3 and 5 act on the three levels as the eight colour directions, and the three of the band 3' on the two levels as the three weak directions. They are placed by the observer and removed by the registered write, and they stay in their cell. The neutral direction is a number on each framed species. | A mode that leaves its cell and is read by a second observer with its direction intact. For the photon, two transverse polarizations and their coupling to a charge. |
| Higgs boson | The block with one −3 load has the labels of the Higgs doublet. It is a framed load under exclusion, with the sign −1 under a full turn of the cell. | A neutral scalar resonance, and a weak direction selected by the settled state. |

## The contents of one observer

The five least-cost levels of one cell are three levels of the +2 load and two levels of the −3 load. A content is a filling of these levels. The labels of a block come from the twelve port turns in second quantization: the eight directions on the three levels give the colour multiplet, the three directions on the two levels the weak multiplet, and the sum of the twelve turns the total port load, which is −6 times the hypercharge. The table of fields enters only in the last column.

| +2 loads | −3 loads | States | Colour | Weak | Hypercharge | Class | Full turn of the cell | Field with these labels |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- |
| 0 | 0 | 1 | 1 | 1 | 0 | 0 | +1 | a neutral singlet |
| 0 | 1 | 2 | 1 | 2 | 1/2 | 3 | −1 | the conjugate of L, and the Higgs doublet |
| 0 | 2 | 1 | 1 | 1 | 1 | 0 | +1 | the conjugate of e_R |
| 1 | 0 | 3 | 3 | 1 | −1/3 | 4 | +1 | d_R |
| 1 | 1 | 6 | 3 | 2 | 1/6 | 1 | −1 | Q |
| 1 | 2 | 3 | 3 | 1 | 2/3 | 4 | +1 | u_R |
| 2 | 0 | 3 | 3̄ | 1 | −2/3 | 2 | +1 | the conjugate of u_R |
| 2 | 1 | 6 | 3̄ | 2 | −1/6 | 5 | −1 | the conjugate of Q |
| 2 | 2 | 3 | 3̄ | 1 | 1/3 | 2 | +1 | the conjugate of d_R |
| 3 | 0 | 1 | 1 | 1 | −1 | 0 | +1 | e_R |
| 3 | 1 | 2 | 1 | 2 | −1/2 | 3 | −1 | L |
| 3 | 2 | 1 | 1 | 1 | 0 | 0 | +1 | a neutral singlet |

The twelve blocks hold 32 patterns. Every block is one multiplet. The patterns by class 0 to 5 number 4, 6, 6, 4, 6 and 6, as in the [class theorem of the particle paper](../../../../paper/tex_fragments/DEFECT_PARTICLE_CLASSES.tex). An observer reads the two counts of its content, which name the block, and the ports of its loads. The full turn of the cell gives −1 on the blocks with one −3 load and +1 on the others.

The fillings are those of loads that do not act on each other. The registered candidate keeps Interval Echo's agreement energy of 8 on the framed loads; with it 8 of the 11 fillings of one cell have the number of states of the exterior algebra and 5 also obey the brackets of the twelve turns, and with none all 11 do. [Receipt, section matter](../results.json)

## The writes that change a content

A gateway writes when the counts of a framed species at its two observers differ by two or more: one load moves to the observer with fewer. Of the 78 pairs of blocks, 37 admit a write. Each of them keeps the class sum modulo six, in 21 channels by class. A write with two +2 loads beside none turns the conjugate of u_R into two d_R. A write with two −3 loads beside none turns the conjugate of e_R into two blocks with the labels of the conjugate of L. The exchange of whole contents changes no block.

## The class as a record

The class of a content is a function of its two counts, which its observer reads. It is also recorded on the gateways. The class that a service carries across a gateway is a function of its shared record, and the class of an observer's content equals its class at the start plus the signed sum of the registers of its three gateways, at every service of the nine runs below. A write changes the classes of its two observers by a conjugate pair: +2 and −2 for a +2 load, 3 and 3 for a −3 load. Ten writes of these runs make a conjugate pair from two contents of class zero, with the classes 1 and 5, 2 and 4, or 3 and 3. No write ends in two contents of class zero. [Class register](../gateways.py) · [Receipt, section gateways](../results.json)

## The registered load of a cell

| Band of deviations from one unit per port | Modes | Acts on | Weight against the port turn | Rate of the registered repair |
| --- | ---: | --- | ---: | ---: |
| 3 | 3 | the three levels | 0.260742 | 1.381966 |
| 5 | 5 | the three levels | 0.184658 | 3 |
| 3' | 3 | the two levels | 0.044721 | 3.618034 |

The eleven modes give eleven independent directions on the five levels that close. They are the directions of the colour part and of the weak part of the port turns. [Frame witnesses](../frames.py)

## The spherical federations

Every level of every observer is filled with probability 1/2 at the start. Once repair is complete, the counts of each species differ by at most one over the federation.

| Observers | Seed | Rounds | Contents once repair is complete, as (+2 loads, −3 loads) × observers |
| ---: | ---: | ---: | --- |
| 20 | 11 | 4 | (1, 1) × 12, (2, 0) × 1, (2, 1) × 7 |
| 20 | 12 | 3 | (1, 1) × 14, (2, 1) × 6 |
| 20 | 13 | 2 | (1, 1) × 5, (1, 2) × 2, (2, 1) × 10, (2, 2) × 3 |
| 80 | 11 | 8 | (1, 0) × 4, (1, 1) × 35, (2, 0) × 8, (2, 1) × 33 |
| 80 | 12 | 40 | (1, 1) × 40, (1, 2) × 1, (2, 1) × 39 |
| 80 | 13 | 20 | (1, 1) × 56, (2, 1) × 23, (2, 2) × 1 |
| 320 | 11 | 53 | (1, 0) × 7, (1, 1) × 177, (2, 0) × 2, (2, 1) × 134 |
| 320 | 12 | 132 | (1, 0) × 1, (1, 1) × 170, (2, 0) × 6, (2, 1) × 143 |
| 320 | 13 | 121 | (1, 1) × 156, (1, 2) × 2, (2, 1) × 156, (2, 2) × 6 |

At this filling the settled federations hold the blocks with the labels of Q and of its conjugate, with a few colour triplets or antitriplets that are weak singlets. After repair is complete no write acts, so every content keeps its block. Contents move between observers by the exchange and do not combine: two contents that meet change places.

## Which contents last

A content in a sea of equal contents is untouched by the write when each of its two counts is within one of the count of the sea. Two seas are neutral singlets: the empty content and the full content.

| Sea | Contents that last | Labels |
| --- | --- | --- |
| (0, 0) | (1, 0), (0, 1), (1, 1) | d_R; the conjugate of L and the Higgs doublet; Q |
| (3, 2) | (2, 2), (3, 1), (2, 1) | the conjugate of d_R; L; the conjugate of Q |

The blocks (1, 2), (2, 0), (3, 0) and (0, 2), with the labels of u_R, its conjugate, e_R and its conjugate, are split by the write in both seas. On 320 cells with every level filled with probability 0.05, the contents that remain are the empty one and the three that last in it, for all three seeds; with probability 0.95 they are the full one and the three that last in that. A block with the labels of a colour singlet made of three +2 loads is taken apart into three colour triplets.

## Candidates by particle

| Particle and conjugate | Closest object | Records of observers | What is missing |
| --- | --- | --- | --- |
| **Up quark** · ū | Block (1, 2), a colour triplet and weak singlet of hypercharge 2/3, and one of the two weak components of block (1, 1). Conjugate: block (2, 0). | The two counts name the block. The turns answer as a colour triplet. | Tie with charm and top. Blocks (1, 2) and (2, 0) are split by the write in both neutral seas. A weak direction that separates the components of Q, and travel with colour-singlet scattering. |
| **Down quark** · d̄ | Block (1, 0), a colour triplet and weak singlet of hypercharge −1/3, and the other weak component of block (1, 1). Conjugate: block (2, 2). | As for the up quark. | Tie with strange and bottom. The same two measurements. |
| **Charm quark** · c̄ | The blocks of the up quark. | The same records as the up quark. | A second copy with a charm-tagged weak transition. |
| **Strange quark** · s̄ | The blocks of the down quark. | The same records as the down quark. | A second copy with a strangeness-changing transition. |
| **Top quark** · t̄ | The blocks of the up quark. | The same records as the up quark. | A third copy with its own production and decay records. |
| **Bottom quark** · b̄ | The blocks of the down quark. | The same records as the down quark. | A third copy with its own production and decay records. |
| **Electron** · positron | Block (3, 0), a singlet of hypercharge −1, and one of the two weak components of block (3, 1). Conjugate: block (0, 2). | The two counts name the block. Block (3, 1) takes −1 under a full turn of the cell and block (3, 0) takes +1. | Blocks (3, 0) and (0, 2) are split by the write in both neutral seas. A weak direction that separates the charged from the neutral component, electric charge read through a neutral direction, and the sign −1 under a full turn on the singlet. |
| **Muon** · antimuon | The blocks of the electron. | The same records as the electron. | A second copy with a decay to the first. |
| **Tau** · antitau | The blocks of the electron. | The same records as the electron. | A third copy with its own decay records. |
| **Electron neutrino** · antineutrino channel | The other weak component of block (3, 1). | The count of −3 loads and the sign −1 under a full turn. | Production and detection beside an identified electron. |
| **Muon neutrino** · antineutrino channel | The same component. | The same records. | Production and detection beside an identified muon. |
| **Tau neutrino** · antineutrino channel | The same component. | The same records. | Production and detection beside an identified tau. |
| **Photon** · self-conjugate | None. The neutral direction of the turns is a number on each framed species, and no deviation of the registered load carries it. | The total port load of a content, through its two counts. | A neutral mode that travels with two transverse polarizations and couples to a charge. |
| **Gluon** · eight colour components | The eight deviations of the registered load in the bands 3 and 5. | The port record of a +2 load changes by up to 0.646668 after one moved unit, and the order of two moves changes it by 0.373809 on average. | A mode that leaves its cell, and colour-singlet scattering. |
| **W boson** · both signs | The three deviations in the band 3', and the write of a −3 load between two observers. | The port record of a −3 load changes by up to 0.387549 after one moved unit. The write is in the shared record of its gateway. | Charged and neutral spin-one resonances resolved on travelling modes. |
| **Z boson** · self-conjugate | None apart from the objects of the W boson. | The same records. | A weak direction and a neutral direction that mix. |
| **Higgs boson** · self-conjugate | Block (0, 1), with the labels of the Higgs doublet. | The count of −3 loads. The block takes −1 under a full turn of the cell. | A neutral scalar resonance and a weak direction selected by the settled state. |

## Replay

```sh
python -m model.candidate_laws.frame_transport.particle_search.study --check
python -m pytest -q model/candidate_laws/frame_transport/particle_search
```

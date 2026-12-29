# Two exclusive paths reach one receiver through the same inlet · OW-04, OW-07

**Observer 237 catches one marked payment on its first receipt after either 25-contact flight.** Observer 170 can tell which path it took. The shared arrival and the preserved route record are two different experimental readings. [Original absorber paths](../README.md) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=same-inlet-237)

### 1 · The freely issued payment

Use the bounded Level 202 [two-absorber preparation](../capture.py). Give each former absorber (390 and 1640) one resident unit so it can pass the science payment onward. Extend both guides, prepare 237 vacant and give 170 one resident with its first door pointing to 237. The original witnesses stay vacant. Give 158 one grant. Setting just the first door at 155 selects one of the paths. Every subsequent payment through capture follows unrestricted repair. The first twelve contacts on each arm repeat the earlier archive, including the issue and receipt bytes.

| Former absorber | Thirteen-contact extension to 237 |
|---|---|
| 390 | 390 → 389 → 412 → 415 → 408 → 397 → 210 → 215 → 208 → 233 → 168 → 175 → 170 → 237 |
| 1640 | 1640 → 1617 → 1622 → 1619 → 1628 → 1605 → 1606 → 1603 → 164 → 189 → 190 → 187 → 170 → 237 |

The extension arms first meet at 170. Both enter 237 from the same immediate payer. On the frozen graph of 6,426 active registers, excluding 158 and the original path interiors, the least possible maximum distance from the two starts to a shared predecessor is twelve contacts. The common last edge raises the minimum to thirteen. This is a distance in contacts on the tested graph. Following one branch out from 155 to 170 and the other back gives a projected loop of 46 distinct homes. It encloses 23 six-valent corners and no original five-valent corner. [Enclosure check](enclosure.py)

### 2a and 2b · What the three receivers record

| Chosen arm | 155 | 170 | 237 | Closing receipt at 237 |
|---|---|---|---|---:|
| Through 390 | `0d 08` | `0b 0a` | `0c` | 2 |
| Through 1640 | `0d 0a` | `0d 0a` | `0c` | 2 |

Each byte names an incoming or outgoing port and the source mark. At 170 the different incoming words name 175 and 187. Its outgoing word names 237 in both cases. Observer 237 sees the mark from 170 on its first credit and issues nothing. A separately funded pilot at 248 then pays 237 on its second credit. On fresh copies, one more grant at 237 pays witness 238. Both ends record that single issue. Zero grants fail on both arms.

- Leave 170 vacant. It absorbs the arriving work on its first credit. Observer 237 receives only the pilot on credit 1 and now needs two grants to pay 238.
- Withhold the source grant. The science books remain empty. The pilot and two-grant price at 237 repeat.
- Erase the source mark while keeping its grant. Observer 237 reads `04` on the open paths and retains the one-grant saving.

These are identical local capture, work and clock readings at 237 for two different routes. An observer comparing 170’s first incoming word with either arm distinguishes them all the way through the common capture. No relative-phase preparation or interference fringe has been measured. For a proposed quantum analyzer at 237 alone, the interference term is proportional to the overlap of the two path records retained elsewhere. If the two distinguishable receipts at 170 are represented by orthogonal record states, this term vanishes for every relative phase. An experiment that restores a fringe would have to specify how its analyzer controls that record and any copies. The native trials here select the paths on separate preparations.

Run `python3 -IBS read.py` for the independent check against the original paid paths and contact chart. Run `python3 -IB pilot.py` with the candidate environment to reacquire all sixteen preparations, 48 work bids and sixteen physically marked closures. [Observer records](books.json.gz)

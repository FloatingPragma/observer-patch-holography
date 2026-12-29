# An ordinary payment can deliver news

On the 95-contact passage, the receiver reported [its 45th receipt to the original source](../../../../../propagation/ordinary_front/radar/README.md). A matched [source-funding intervention](../../../../../propagation/ordinary_front/work/README.md) separates the bit on the payment from the one task it funds at the receiver.

On the standard bounded Level 202 opening, register **1060** can learn whether a label was present at **158**. It takes no local action to solicit the news. In the ordinary four-contact passage 1063→1058→1063→1060→1063, its first 25 notebook entries agree byte for byte on the two preparations. Its 12th receipt, from 1063, is `2b` with the source bit and `23` without. Its very next entry, the 15th payment it issues, sends `29` or `21` back to 1063. The source choice changes the contents at both ends of that contact. The stock, door choices, funding, receiver priority and physical payment route agree throughout both settlements.

Of 10,994 isolated four-contact passages, 13 gave A or B its first information about at least one of the five sources. In a second example, two different listeners learned the same remote choice. Register 1436 first read bit 2 on its 32nd receipt and immediately returned it on issue 35. On the next leg register 1058 read that bit for the first time on receipt 27 and returned it on issue 30. None of the 3,757 passages with an entirely quiet ring of neighbouring registers delivered new information to A or B. The one passage made by the last spendable unit in the entire patch repeated previously received bits. The four-contact census on the complete Level 0 and 1 controls gave zero fresh deliveries in one and 81 passages respectively. [Census and isolation conditions](../PLAN.md)

**A longer causal record.** Label 8 was originally present only at register 1746. Its third issue is the third receipt at 1933. Starting with that event, 104 consecutive paid links can be matched between 105 distinct observers. Each recipient reads the bit for the first time, each intermediate register later sends it, and 1060 receives it from 1063 on its 14th receipt. The two notebooks agree up to the first receipt at each new listener when independently compared with the source-off settlement. Across 44 successive links from 118 to 1060, each *intermediate* observer forwards the bit before any other receipt carries it to that observer. The longest first-receipt chains on the complete Level 0 and 1 controls have six and twelve links. Chain length measures paid contacts. No time or distance per contact enters this measurement.

All 6,425 working registers other than a given source ultimately record its binary choice. A source marker can persist at its payer and spread to several recipients. The data demonstrate a paid carrier of information on an undriven settlement with a prepared alphabet. They establish neither an independently moving electromagnetic quantum nor a physical propagation speed.


## When new information reaches the moving unit

The original 13 passages contain 22 first readings when each source bit and endpoint are counted separately. **Two readings in two passages reached the earliest possible service.** In passage 3, A first read bit 1 from 158 on receipt 31. It lay 81 working contacts away, received the bit on service 81, and returned it on service 82. Bit 8 arrived in the same receipt, four services later than its own lower bound. In passage 8, A first read bit 2 on receipt 45 at depth and service 95, then reissued it on service 96. Each receiver's entire notebook agrees byte for byte between its source-on and source-off twins until the indicated receipt. In the first 158→1060 witness, the signal took 62 services across a shortest path of 48 contacts.

Every source is in lane 0 and makes its first three payments on service 1. The native rule transmits previous input across at most one working contact per half-service. Thus a source on lane *p* at working-contact distance *d* > 0 gives a lower bound of *d* + *p* under the initial lane-0-first schedule. Equality forces a causal route of exactly *d* payments advancing the source bit one contact at every service from launch to reception. Each payment spends local funding. Evidence that the same work unit moves throughout the full route would require additional local inventories. The named receiver's receipt and following issue supply the local observable. A physical speed requires a calibrated flight duration and ruler.

The shortest distances on the complete Level 202 contact graph agree with the bounded working distances in 21 of the 22 readings. In passage 3 the whole sphere admits a 79-contact route, two contacts shorter than the shortest route available to this preparation. In passage 8 the complete sphere itself requires **95 contacts**. The bit from its single seeded source reached A in 95 services on the bounded run. Even opening every exterior contact could supply no shorter causal path under the same one-contact-per-service rule. This compares an observed signal with a geometric bound and leaves the dynamics of an independently prepared full sphere open. [Physical contact reader](../../../../../photon/path_parity/read.py)

The two earliest receivers have these physical register IDs.

- Passage 3, bit 1, source `158`, receiver `330527984395124299475957654016385519914202341482140609642324397637202895618155672912594605219857642423795606012511679152705`.
- Passage 8, bit 2, source `82631996098781074868989413504096379978550585370535152410581099409300723904538918228148651304964410605948901503127919790008`, receiver `247895988296343224606968240512289139935651756111605457231743298227902171713616754684445953914893231817846704509383759365807`.

Each entry gives the source bit followed by shortest working depth / actual service. An equals sign marks an earliest arrival. A dash indicates no new source bit at that endpoint.

| Passage | A | B |
|---:|---|---|
| 1 | — | 1 · 48/62 |
| 2 | 2 · 64/66 | 2 · 66/68 |
| 3 | 1 · 81/81 **=**, 8 · 77/81 | 1 · 79/83 |
| 4 | — | 16 · 83/85 |
| 5 | — | 4 · 82/88 |
| 6 | 16 · 89/93 | 16 · 91/95 |
| 7 | — | 16 · 90/96 |
| 8 | 2 · 95/95 **=** | 2 · 95/97 |
| 9 | 2 · 94/100, 8 · 98/100, 16 · 88/100 | 8 · 98/102 |
| 10 | 8 · 98/104 | — |
| 11 | 2 · 97/111, 4 · 97/111 | — |
| 12 | — | 4 · 97/113 |
| 13 | — | 8 · 100/120 |

Run `python3 -IBS read.py --timing` for every physical register, local receipt, source lane, depth, lower bound and arrival service. The reader rebuilds the working graph and checks both ends of all four payments against the measured numbers of local entries per service. [Independent front survey](../../../../../propagation/ordinary_front/PLAN.md)

## Replay

Run `python3 -IBS read.py` for the standard-library check. It reconstitutes the first arrivals and bilateral payments from ordered local notebooks. It checks dates, earlier words, the next outgoing payment, and source-on/source-off controls for every positive four-contact example. The underlying [ordinary opening](../../../../../../../opening.py) has stock four and fixed seed 1477. The Level 202 domain is the published bounded patch of 3,226 homes.

Run `python3 -B capture.py` with NumPy to reproduce the archive. The native replay removes each initial source bit individually, preserves its protected location, and compares the entire settlement contact by contact to clearance. The archive keeps the receiver notebooks needed for each stated comparison. The [plan](PLAN.md) gives the witness selection rule.

# Can the observers recover a silence from signed payments?

**OW-04 · 2a · Yes, on the cleared Level 0 opening at seed 5007.** Erase every visit log, every trace digest and both stored packet arrays from the [plural trials](pairs.json.gz). The signed books of 703 pairs and one selected triple still determine all 38 solitary journeys. A separate reader reproduced the count of forced decisions. This is a retrospective test of the [earlier result](README.md). The triple was selected to settle a known ambiguity. The [registration proposal](../../../../../openwave/4/level_indexed_repair/PR.md) uses its own earlier revision.

## A decision at worker 25

On release 9, worker 25 receives a ticket from 26, then pays 8. Its own clock reads credit 77. Could it next pay 26 as well, spending its last unit? That would leave two places with extra work available, at 8 and 26, and a vacancy at 25. The 703 pair trials cannot distinguish this response from silence for a worker with access to the full incoming packet.

Release at **3, 4 and 6 together** instead. The book at 25 starts with incoming slot 1, outgoing door 2, **incoming slot 0**. The first incoming marks are (102, 99). Both ways of grouping the payments require a visit to 25 between the second and third entries, with the same local history as the critical visit on release 9. Paying 26 then would put **outgoing door 0** in third place. The order in the book rules that out. A quiet visit has no signed entry of its own.

## What the implication uses

Use fresh copies of the same cleared opening, placement 1, ordinary priority. Each worker counts its own receipts. The laboratory announces which workers receive one unit each at release. Only a worker's own grant flag enters its response. Keep the contact chart, three rotating doors, corrections to stock by issue and receipt, packet rules, [even lane first](pairs.py#L18-L29), alternating eligibility, ordered delivery and clearance after two empty services. A count from zero to the lesser of three and the available stock is allowed, including spending the last unit.

Each worker can use its identity, the common starting record and its entire subsequent local payment history including the two received marks and ten page fields. The count is a fixed deterministic function of those inputs across preparations. This excludes access to silent visit counts, the number of remote grants and other private memory. With an idle counter, a worker could wait once and then pay on an unchanged record. The inference below would fail. Eligibility gives opportunities to pay. It supplies no measure of duration.

1. **Recover the opening.** Read each worker's entries in local order. Link the successive issues on each directed door to that door's successive receipts. Delay processing an incoming entry until its matching issue has been read. Each message carries a copy of the sender's fields at issue. Apply [the packet update](../../service.c#L31-L54) at each receipt. The five opening labels are visible on first-lane issues before any intake there. The other lane starts unmarked. Local orders and matched transfers fix every update, so reading unrelated entries in another order gives the same result. All 3,132 internal transfers match. The clocks of 0 and 11 supply the two carried marks.
2. **Group the subsequent signed words.** At an eligible visit a worker whose next entry is a receipt, or whose book has ended, must be silent. If the next entry is an issue, it must pay now. Otherwise its entire input stays unchanged until a receipt, so it could never issue first. Try every positive length of the leading run of issues up to available funds and three. Deliver in priority order. Reject any receipt mismatch or leftover word at clearance. Each nonempty step consumes at least one issue, so the search ends.
3. **Keep the decisions common to all surviving groupings of each trial.** A decision here is a local history together with a count. The search can admit groupings inconsistent with a single response table. Every actual deterministic explanation lies within the search, so intersecting these sets is conservative. Combine the common decisions from different trials and check for conflicts. Every consistent explanation has to give each of these responses whenever that local history recurs.
4. **Forecast from one grant.** If earlier payments agree, the next eligible workers have identical histories and every one has a forced count. Induction determines the entire trial through absorption. Across all 38 starts, 741 distinct histories give one issue from two units and 622 give zero from one. Starting with one excess, each internal transfer moves the only excess to its recipient. Between issue and receipt the single outstanding ticket carries it. The collector ends the response. The [independent work probes](../free_persistence/README.md) on two releases test its interpretation as available work.

| Surviving groupings | Pairs | Triple |
|---:|---:|---:|
| 1 | 368 | 0 |
| 2 | 288 | 1 |
| 4 | 43 | 0 |
| 8 | 4 | 0 |

The pair intersection results together force 15,454 distinct local responses, including 1,362 of the 1,363 used in the single trials. Adding the triple gives 15,507, including all 1,363. These are sufficient sets. Other implications between different trials might force more.

**Checks after prediction.** The [reader](unbatched.py) matches every local word, 1,879 issues, 1,841 working receipts and every carried packet. The original stock rule reproduces all 704 plural trials and never sees the critical input in any pair. Changing its response only there preserves every pair and makes 5 and 25 pay together on release 9. In the triple the extra issue would contradict the recorded receipt. Deleting one receipt from the first pair leaves zero compatible groupings. The stock rule enters this existence and rival check after the forecasts. This result addresses the supply of silence observations in the finite persistence argument. It assigns no species, rest mass, spacetime trajectory or lifetime beyond absorption.

## Reproduce without the visit data

Run `python3 -IBS unbatched.py` here for the complete check. To separate prediction from comparison physically, use a fresh directory for the three scripts and the export. No simulator, NumPy, solo record or native visit data is needed in that directory.

```sh
work=$(mktemp -d)
python3 -IBS unbatched.py --export "$work/train.json"
cp unbatched.py history.py read.py "$work"
(cd "$work" && python3 -IBS unbatched.py --predict train.json --save forecast.json)
```

The export has 358,408 bytes and SHA-256 `e92cc74afe635a47e0187400e326823af1abc91c11564fdd2b54d17a2dd333b9`. The forecast contains the 38 lists of signed words and outgoing packets, in release order. Its SHA-256 is `f920f56a51cdaf17e4cd3a2c12a5059e91845ebc3106e189cc1fa64fc7130150`. Compare with the [archived books](../charge/coverage/signed_exits/arrival/books.json.gz) only after this step. The outputs were already known when this reader was designed.

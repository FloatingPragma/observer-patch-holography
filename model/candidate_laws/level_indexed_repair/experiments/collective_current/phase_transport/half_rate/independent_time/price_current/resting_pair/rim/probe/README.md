# Which payment can D predict for U?

**2a · OW-03/30.** From two ordinary requests on one stopped copy, D predicts whether U receives from C alongside the next S on the untouched copy. This worked **719 times in 720** on the first new panel. In the miss C arrived before S. The finer comparison distinguishes moving the signal from changing the clock mark.

[Joint measurement with unchanged local probabilities](RESULT.md) · [Return timing from X](../relay/README.md) · [Reader](read.py) · [Native acquisition](acquire.py)

## The experiment

On the first bounded Level 202 mounting use opening 54 and ordinary priority. Take [the two paid preparations](../../README.md) A and B in all four combinations. Add three, six or nine grants at one of 30 rim sites at release. No later funding. U (65180) counts receipts from P (65157). At P5 through P10 stop copies after the entire intake. Each letter in a test offers one ordinary payment to D (65178), C (65183) or X (65176), with everyone else only receiving. Use separate copies for each test and retain every refusal. U reads the next signals on the original free continuation.

The 744 development stops include 24 with no extra rim grants, of which eight at P5 and P6 had known answers. Each further panel has 720 stops. These are repeated observations on a selected apparatus. The plans were fixed at [three](PLAN.md), [six](NEXT.md) and [nine](ARRIVALS.md) grants respectively. The rows below give counts correct.

| Comparison | Three and reference | Six | Nine |
|---|---:|---:|---:|
| Number of stops | 744 | 720 | 720 |
| Rigid rotation predicts D’s last payment | 722 | 679 | 664 |
| Repeat the P5 prediction every P | 548 | 523 | 516 |
| Swap control predicts refusal | 744 | 720 | 720 |
| Last payment predicts the change to the next P | 740 | 708 | 702 |
| Resting prediction for C with next S | 734 | 700 | 686 |
| First D offer alone | 388 | 402 | 400 |
| Second D offer alone | 718 | 663 | 656 |
| Either D offer addresses C | 744 | 719 | 714 |

### Can a job recover the lost sign?

Read the last recipient in DDCXDCD. The resting model predicts C then Y alternating on either single, refusal otherwise. At three extra grants all 22 errors were refusals. Each single missed at P7–10 for 63134, P8–10 for 63122 and P9–10 for 63116 and 65256. DDCXCDD always refused. In a separate prediction of the C companion bit at successive P marks, read the last C as 0 to 1, Y as 1 to 0, refusal as unchanged. That interpretation was selected on the first panel.

At the [two identical windows](../PHASE.md) with A at 63134, the answers at P9 and P10 are identical on **all four** tests including DCDXDCD and DD. Only six of 166 stations change spendable count or ready door. None of the seven stations of the detector changes either. Thus any additional requests confined to those seven give the same new payment responses, as long as other service stays suspended and old ordinals are withheld. The experiment rules out repairing that sign using such a detector. It leaves longer records and external inputs available.

### When can U’s own history fail?

The resting prediction for C accompanying S is no for neither, yes for both, and yes on even P counts for either single. DD predicts yes if either request pays C. With six extra grants, compare pairs at the same P and capture setting with byte-identical U books from release and different actual C answers at the next S. **All 361 pairs** are distinguished by DD. On the development panel this was 222/222 and at nine grants 487/490. Pair counts share histories.

The one six-grant miss was 65244 with both at P10. S and P arrive together. C then arrives alone. The next S arrives with P. D predicted the C arrival correctly, but missed the companion at S. We retained this failure.

## A return opportunity can pass in silence

The [next test](ARRIVALS.md) asked whether C appears in the **next nonempty intake** and whether S does. Forecast C by DD and S by its absence from the stopping intake. At nine grants each test gave 719/720, as did their conjunction. The separate two-layer calculation of the entire payer set also gave 719/720. All missed the blank at 64164, P10. No one pays U on the first opportunity. Its next recorded intake has C, S **and** P. An empty opportunity writes no timestamp on U’s clock.

The calculation follows from [ordinary service](../../../../../../../../../service.c). For each potential sender count how many jobs it takes to reach U from the next door. Add its spare to the number of its neighbours that reach it on their next service. A visit spends up to three, once per door. The sender pays U just if the total reaches the required job. Each neighbour can be checked the same way from its own last issue and trailing receipts. For C the inputs other than D fall short by one except on two six-grant stops and three nine-grant stops, where the shortfall is three and D does not pay C. On every stop D reaches C on ordinary service exactly when DD finds a payment to C. Those conditions explain the two-request test at the first opportunity.

**Follow-up using only local records.** At four contacts or closer, count receipts after the last issue and advance its door once. Verify those counts against each site's opening and signed ledger. Apply the rule twice, retaining an empty return in the calculation. The outer layer can affect U at the second opportunity at the earliest. Each stage needs only the next inner layer and its neighbours. The checker predicts both returns from the stopped pages, drops empty results when comparing to U, and verifies the first S and its exact companions. S occurs by the second opportunity on **2,184/2,184** stops. It misses the first once at six extra grants and seven times at nine. This follow-up uses the same evidence that exposed the silence. It establishes no duration for a silent interval, no new frequency standard and no dispersion law.

## Replay

Run `python3 -IBS read.py`. The reader checks all signed cuts, both endpoints of each new payment and the four request sequences against the [reference](../../second.json.gz), [three](../runs.json.gz), [six](../relay/six.json.gz) and [nine](nine.json.gz) free archives. With the native controller run `python3 -IB acquire.py three`, then repeat with `six` and `nine`. These compare decompressed receipts byte for byte with [three](requests.json.gz), [six](six_tests.json.gz) and [nine](nine_tests.json.gz). The nine-grant run also repeats the unstopped acquisition. None of the replay commands writes over a record.

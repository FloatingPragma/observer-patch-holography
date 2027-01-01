# Four controlled turns on one release

**2a and 2b · Level-indexed repair v0.1.** At slot 3476 on a bounded Level 202 patch, the first incoming sign is equally often positive and negative. So is the second. Ask about the opposite outlet and their agreement stays at one half. Ask instead about the adjacent outlet and agreement goes from **certain to impossible and back**. Observer 3667 can recover both signs from a single receipt and its retained page.

| Turns among four commands | Opposite outlets agree | Adjacent outlets agree | 3667 gets mask 3 on the adjacent question |
|---:|---:|---:|---:|
| 0 | 2/4 | 4/4 | 2/4 |
| 1 | 2/4 | 2/4 | 1/4 |
| 2 | 2/4 | 0/4 | 0/4 |
| 3 | 2/4 | 2/4 | 1/4 |
| 4 | 2/4 | 4/4 | 2/4 |

Count each opening `0001 0010 1101 1110` once per question and command word. These are supplied ensembles selected after recording the full table. The four possible ordered pairs at the opposite question occur once each. The same fractions hold on both complete spheres below. They sample a cosine at four positions. A second panel, `0000 0001 0001 0010 0111 1010 1101 1101 1110 1110`, gives **4, 3, 1, 2, 4** receipts with mask 3 in ten on the adjacent question, with fair single signs and **3 in ten** throughout on the opposite one. It distinguishes one turn from three. Repeated strings carry repeated weight.

**What the second measurement establishes.** A controlled turn acts on the previous delivery. It changes a correlation at fixed individual probabilities. A [single calibration](CALIBRATION.md) covers every mixture satisfying the measured symmetry conditions, in both a qubit and a classical description. Giving 651 one further comparison splits two preparations the first observer identified. A description that keeps them identical then incurs at least **50 percentage points** of error on one of them. The extra report matters even though 3667 keeps exactly the same record.

## Follow a delivery

| [Opening](../../../../../../../../../../../../../../opening.py) | Four writers | Four outlets in order | Last reader | Payments, adjacent / opposite / with extra report |
|---|---|---|---:|---|
| [Level 4](cycle4.json.gz) | 1640, 1994, 2021, 1949 | 5528, 2478, 1, 749 | 5535 | 375 / 392 / 446 |
| [Level 5](cycle5.json.gz) | 3788, 3794, 3821, 3827 | 3912, 12543, 2753, 3614 | 3249 | 376 / 410 / 469 |
| [Bounded 202](cycle202.json.gz) | 1116, 1122, 1713, 1705 | 3476, 4421, 651, 750 | 3667 | 376 / 408 / 449 |

Numbers are compact slots. The archives give the physical addresses, contacts and door order. The bounded opening supplies the contacts only. [Layout](layout.py) prepares hands, stocks, four rings and a detector. The two-question openings use 301, 300 and 298 units respectively. Installing the optional path adds 29, 30 and 30 units respectively, before any settings are used. Only the writers have signs, mask 3 for bit 0 and 7 for bit 1. Mask 0 is blank. These two sign values are an encoding chosen for this experiment.

1. Each writer pays once. The first four forks now have one receipt apiece. Commands never read the payload or rewrite the input.
2. Each fork can pay down two routes. Outlet $i$ of this stage merges routes from forks $i$ and $i+1$ modulo four. Each route has an empty relay whose first payment goes forward and whose second goes to a separate empty neighbour. Give it two units early and it sends a blank forward. Give it two after its first incoming payment and it sends that sign forward.
3. For a straight command give the four relays on the $i+1$ routes their two units early. Give each loaded fork two units to pay down both routes. Give the four other relays their units last. For a turn exchange early and late. Each empty merger receives one blank and one sign. It pays their union into the next stage. The service advances freely to rest between grants to groups. Each stage uses 24 units for either command.
4. The next command acts on those deliveries with fresh relays. After the fourth, each final outlet has one receipt. Give **one** more unit to outlet 1 for the adjacent question or outlet 2 for the opposite question. Both reach outlet 0 through the same door. Its second receipt completes the pair. Its next payment reaches the last reader. The last reader gets mask 3 exactly for two zeros.

For example, write `1100` on the patch. With zero through four turns, first taking turns and then straight commands, the complete words at 3476 for the adjacent question are `3b3c3a 3b1c3a 1b1c1a 1b3c3a 3b3c3a` in hex. Divide each of the first two bytes by eight and drop the remainder. At 3667 the four incoming pairs 00, 01, 10 and 11 give page owners **3667, 3476, 3659 and absent** respectively, with stamp 1 whenever present. This uses the existing [pair record](../../../../../../../../../../../../../../service.c). It works for either question.

## Checks and limits

* All 16 inputs, all 16 command words and either question give 512 trials per placement. Forward and reverse service traversals agree on all original questions and all additional reports. At each fixed question every input and word has the same directed payment counts. Through the write and four stages the cumulative totals are 4, 54, 128, 226 and 340. These are accounting checks. The clocks used for the answers are the readers’ own receipts.
* One turn shifts the code left once. Four restore all five final books and pages on **every** input. Intermediate records survive. In the [earlier notation](../README.md), arrange wires as $(a,d,b,c)$. The five split symbols cycle as $1,5,6,2,1$ with 7 fixed. The panel `1100 0011 1111` uses splits 1, 6 and 7. Even the opposite agreement on each ticket stays fixed in that panel, but the adjacent test there detects only odd versus even turns.
* [Close both routes early](early.json.gz) at the first stage. On that three-ticket panel, either question, all placements, the same spending gives only blank final payments. [Arm the four stages together](cascade.py) after the write instead. Release each of the remaining 32 grants on its owner's first receipt. On `1100` every complete tape matches, for 16 words, two questions and both traversals on each placement. This removes the need to wait between stages for that protocol. The grants, configuration and choice of detector are supplied.
* [One further report](CALIBRATION.md#one-extra-bit) uses a path installed from the start. With it idle, all 512 original tapes per placement still match. With it active, the readers can compare the unused pair after the first answer. Pooling their reports is an analysis of matched trials. The experiment does not send the last reader a copy of the other observer's book.

This apparatus replaces the controlled individual issues in the [two half turns](../README.md) with grants and ordinary service. It uses a new preparation. It does not turn an already completed [three-pair source](../../../../../choice/trine/quarter/completed/README.md). The count of commands supplies no free-running frequency, proper time or energy. The experiment gives no evidence for coherent interference over the classical explanation.

## Replay

Run `python3 -IBS calibrate.py` here. The [independent replay](check.py) uses single payments and checks the archived words and costs. [Calibration](calibrate.py) decodes the final pages, verifies the six preparations and compares the extra report. To repeat the native acquisitions with NumPy and a C compiler run the following without `--record`.

```sh
python3 -IB acquire.py
python3 -IB control.py
python3 -IB cascade.py
python3 -IB extra.py
```

Archive keys concatenate four input bits, four commands (1 means turn) and the question (1 adjacent, 2 opposite, 3 adjacent with another report). The early control omits the fixed commands. Rows contain cumulative counts and the full payment tape in hex. Question 3 adds the last reader's page. The columns list participating slots and tape offsets. The check uses SHA-256 of the decompressed data.

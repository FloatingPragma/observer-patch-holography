# P buys a second measurement with three payments

**2a and 2b · Level-indexed repair v0.1.** P has two possible explanations for its entire ordinary payment book. Waiting until settlement can leave them indistinguishable. On another copy P uses its own holdings to pay each of its three doors once. **One further yes or no on P's own book separates the alternatives.** The result predicts replies on H's clock and the subsequent costs of a job at P and D. A classical payment cycle accounts for this phase signal.

[Predictions before acquisition](PLAN.md) · [First records](books.json.gz) · [Equal final funding](balanced.json.gz) · [Independent settlement](verify.py) · [Observer comparison](read.py)

## The comparison

P = 662994 counts incoming payments from H = 662999. On a regular turn P pays three neighbours and records one H receipt plus zero, one or two other receipts. Each digit below is **three minus the receipt count**. It is also the increase in fresh units required for P to buy 360 issues. The reader checks this on separate purchase copies.

| Reading | First preparation FS | Second preparation VS |
|---|---|---|
| P, turns 25–32 | 11110120 | 11110120 |
| P, turns 37–44 after paying an extra triple at 32 | **2**1012010 | **1**1021011 |
| P, turns 49–56 after a second triple at 44 | 02011111 | 02011111 |
| H, new X report in counts 51–58 | 54 | 54 |
| H, new Y reports in counts 51–58 | 54, 58 | 51, 55 |

P can ask at 37 whether it received only one payment. Its next eight-digit comparison after the second triple is again identical. H can still tell the difference using Y reports. The two report series use separate registrations with identical ordinary payments. Each new mark carries evidence of a round trip taking three P receipts **at H**, in the tested windows.

On the [two placements](../../../PLAN.md), keep P, H and D at 321 units, the branch pairs at one and everything else empty. Apply the [four fast choices and two slow choices](PLAN.md) at P counts 8 and 16. Then use mounted permissions at P counts 32,44,…,116. P makes three legal issues in succession before service resumes. The permissions are a laboratory control. P's balance drops by three every time. The measurement uses P's own issue blocks and H receipts. It requires neither a job copy nor payer labels on the two unknown streams. In the eight matched comparisons the earliest difference after the first operation occurs at 34 through 37.

## What stays fixed

In every tested eight-turn strip P receives **three slow and six fast payments** and the job price increases by seven. How often both payments coincide varies. Compare FS and VX against FX and VS, counting each trial once. Initially all four give two coincidences. After one extra triple only FS gives three. This gives a frequency of 1/2 versus zero for a third coincidence. Compare YS and WX against YX and WS and only YX gives three. The price distributions within each comparison coincide again on every even stage and differ on every odd one. P keeps its earlier answers.

**A late control matters.** The separate branch books have identical distributions up to the final measurement. Extending through settlement breaks that equality in six of eight arm comparisons as the senders run low. On a follow-up copy after 128, bring the total grants to two each at F and Y and one each at S and X. All payment records through the measurement match the first releases exactly. Now the complete S,X books depend only on the slow choice, and F,Y,D only on the fast choice, even after settlement. Each registration's two mark histories follow its own branch. Every other ordinary book except P agrees within each four-way comparison. A [separate threshold test](../threshold/README.md) sends a one-turn change directly to H.

**Access matters too.** On the equalized copies P's entire passive payment book agrees within each matched pair, even if the H and X marks carried on every incoming payment are reconstructed. With a Y registration the incoming Y marks already differ at P receipt 18, 21 or 22. Comparing both branches' private records can also disclose the preparation.

## Predictions without retuning

The [balance identity](../../../COUNTS.md) advances the slow branch by one eighth and the fast branch by two eighths per ordinary turn. Each extra triple contributes one eighth to **both**. For ordinary turn t after j extra triples, the respective phases before the payments are

$$x+t-1+j,\qquad y+2(t-1)+j\pmod 8.$$

H has received $t+j$ payments from P at that matched stop. This follows by counting the extra issues. Hence the X reply phase stays fixed on H's counter. Treating both counters as the same time would lose this cancellation.

The [local calculation](wheel.py) enumerates both hands and the possible outstanding leaf receipt on each pair. After two normal turns the eight remaining configurations have distinct residues. A single extra deposit at the middle returns to this set within four turns. Enumerating all 64 pairs of residues gives 32 different initial price strips, each shared by exactly two pairs. After one extra triple their first different price increments differ by one. P asks only that question. No grant label or late report enters the choice.

Reserve the seven strips after the second through eighth operations. Predict where P and D receive deposits and where H first sees the returned marks. For D retain its two other contributions from the [earlier free release](../../../books.json.gz). Every one of those outside counts agrees.

| Reserved reading over 16 active histories | Selected phase correct | Other phase correct |
|---|---:|---:|
| P job price changes | 896/896 | 704/896 |
| D job price changes | 896/896 | 640/896 |
| X report dates at H | 112/112 | 112/112 |
| Y report dates at H | 224/224 | 0/224 |

**Interpretation.** These are two compatible questions on a single history. The initial strip and one later answer identify all eight tested preparations without error on each placement. Any exact positive matrix model treating these preparations as input states and the combined protocol as one fixed measurement must give them mutually orthogonal supports. Each correct effect is identity on its own support and zero on the other seven. This requires at least eight dimensions. A classical label suffices. The experiment establishes an active phase measurement and a transferable work comparison. It does not establish complementary quantum measurements, proper time, a flight duration or the energy of an excitation.

With continuing changes to the fast payments, a [longer intervention](blind/README.md) lets P recover the slow response from thirteen intake sizes. The 72-turn tie breaks on the last reading. Changing only H's share shifts H's dates while P's thirteen answers stay fixed.

## Replay

Run `python3 -IBS read.py` and `python3 -IBS test_turn.py` here. Both archives cover 16 active and 16 passive histories each. The replay verifies 618,808 and 619,808 delivered payments respectively and 1,296 purchase checkpoints for both buyers on the first active histories. For native reproduction run `python3 -IBu acquire.py` and `python3 -IBu acquire.py --balance` in the [native environment](../../../README.md#replay). Both work orders and registrations must agree. The service limits only locate groups in the observers' books.

# How many ordinary turns did P count while H counted 24?

**2a and 2b · Level-indexed repair v0.1 · Two bounded Level 202 placements.** H records 24 payments from P between two marked exchanges. P's intake sizes at both ends agree on two releases. Even the numbers of the later replies from X and their dates at H agree. On one release P counted **24** incoming payments from H. On the other P counted **23**. One question to F separates them. It also predicts whether the price of a job at P rose by one unit or three.

[Prediction for a second grant to Y](PLAN.md) · [Six releases](books.json.gz) · [Clock calculation](clock.py) · [Receipt and price checks](read.py) · [Longer commands](transfer.py) · [Which of Mostaque's clock formulas transfer?](FLOW.md)

**What if H keeps its whole clock?** Between those same two receipts H counts 52 credits on the one-issue copy and 51 on the three-issue copy. The [full credit comparison](modular/README.md) separates the pair and predicts P’s ordinary count on a wider range of commands. [Three measured answers](modular/JOINT.md) test which joint frequencies could calibrate the modular hand.

## A record can settle one question and leave another open

**Credit to Emad Mostaque.** We use [Results 2 and 3 of his relational method](https://github.com/emad-ii/tfp/blob/38712be438c93e6f91ec6fb443898ebe425bacd3/proof/Edition/RelationalMethod.lean#L11-L96). For each record, keep all admissible histories with those readings. A specific answer follows exactly when the set is nonempty and every member gives that answer. We apply his criterion separately to the reply date, the ordinary count and the extra payments. The balance equations, choices of measurements and tests here are OPH calculations.

Use the [same apparatus](../../../../PLAN.md) as the [short commands](../../disturbed/offset/README.md). P, H and D start at 321 units each, S, X, F and Y at one each. P counts ordinary intakes by receipts from H. H counts receipts from P. Tag each window by the P payment received at H during its first ordinary exchange. Match F's intake by P's payment to F in the same issue group. A repeated receipt has its own ordinal at the recipient. The comparison supplies neither absolute ordinal nor P's intervening issue list to the reader.

**A prospective control.** Keep the E30 grants at the slow pair. At P count 32 give Y two units together on the added copies. After intake 48 let P pay its next one, two or three doors before ordinary service resumes. On the one-issue release compare H counts 41 and 65 against the same counts on the original three-issue E30 release. Each string lists seven successive intake sizes at P starting there.

| P and H | P at the first start | P at the second | Did Y pay F at the selected intake? One / three issues | Later X number at H's count on both |
|---|---|---|---|---|
| 662994 and 662999 | 1232222 | 2222321 | F 663005, offset 1, yes / no | 32 at 86, 35 at 94 |
| 1728332 and 1728345 | 3123222 | 3222232 | F 1727667, offset 0, no / yes | 32 at 85, 35 at 93 |

F answers from the **first** window. Offsets start at zero. P's 360-issue purchase on disposable copies rises from 81 to 82 versus 81 to 84 at the first placement and from 82 to 83 versus 82 to 85 at the second. Swapping the bit exchanges both predictions. This is a limit on this specified reader. P can count directly if it keeps the missing part of its book.

## Recovering the count

Write $n$ for the ordinary gap and $f,h,s$ for the extra payments to F,H,S. For stable windows let $x,y$ denote positions on the two eight-position cycles inferred from payments. The [balance identity](../../../../COUNTS.md) and the [two local cycles](../wheel.py) give

$$\Delta x=n+s,\qquad\Delta y=2n+f\pmod 8,\qquad Q=n+h.$$

Here $Q$ is H's actual count difference. At each window P keeps its intake sizes at offsets **0,1,2,4,6**. On each placement these give 32 distinct answers over all 64 starting pairs. Even all eight sizes leave the same two possibilities per answer. They agree on $x$ and have fast labels $e,e+5$ modulo eight with $e$ even. Four fixed positions among eight give at most 26 answers. The two possible fast labels differ in at least one of F's first four Y receipt bits.

For a command of zero to three issues, subtract H's count to remove the unknown ordinary gap. Allow both door orders. The reader receives no command label.

| Extra recipients | $\Delta x-Q=s-h$ | $\Delta y-2Q=f-2h$ | Shift of X report at H |
|---|---:|---:|---:|
| none | 0 | 0 | 0 |
| F | 0 | 1 | 0 |
| F,H | −1 | −1 | +1 |
| F,S | 1 | 1 | −1 |
| F,H,S | 0 | −1 | 0 |

**Why the one bit suffices.** The first column of differences fixes the date shift with no F answer. At zero difference, the three possible fast changes are $0,1,-1$ after subtracting $2Q$. If the starting fast label is known, two final alternatives differ by three or five modulo eight. No two changes on that list can differ by either. Ask F the first Y bit on which its starting labels disagree. This fixes $h$ and gives $n=Q-h$ exactly. For each placement the [enumeration](clock.py) covers 64 starts, eight residues of $Q$ and five commands. Before the bit, 1,792 distinct records determine the command and 256 admit both F alone and the full triple. The measured ties prove one bit necessary in the worst case even for this smaller experiment with the added Y grant.

**Which reply arrived?** Use the first report at H in 41–48, with date $q_0$ and X receipt number $m_0$. The stable cycle delivers three receipts to X per eight slow advances. Predict $(q_0+8k+h-s, m_0+3k)$ for dates in 81–96. Check the original numbers and the three-contact round trip from the two mark registers. The identity check is retrospective. The transient immediately after the command is outside this prediction.

All **30** ordinary gaps and commands, **24** measured price changes and **60** late reports agree. This includes six earlier controls with zero command, 18 earlier commands and six added releases. Eight cases ask F. Moving the starts to all combinations of P counts 38–42 and 62–98 gives 5,550 comparisons on those same histories.

## What resolves a whole missing cycle?

**Retrospective transfer.** Allow [24 through 27 extra issues](../blind/README.md) as well as zero through three. Use H starts 41 and 81. First check the two complete eight-size strips against the stable cycles. Adding eight to each of $f,h,s$ and subtracting eight from $n$ preserves both phase changes and $Q$. The short rule therefore gives two possible counts separated by eight.

This ambiguity occurs on both placements. Compare the added one-issue E30 with B30-25. H counts 40 in both. **Both P strips, both eight-bit F strips and the later X numbers and dates agree.** P counts 40 versus 32. At the first placement both give X numbers 35 and 38 at H counts 94 and 102. At the second the same numbers arrive at 93 and 101.

One further answer is necessary and sufficient for this menu. From the second P strip find the one position in four where F would miss paying P. Both fast alternatives give the same position. Project it back on H's counter into 58–61. Ask P whether F paid there. With a short command the fast response has returned to its cycle by then. With a long command the extra eight or nine deposits at F cover all three issues on each of the first five regular turns, even ignoring Y's returns. The sampled intake is among those five. A payment therefore selects the longer command. On the tied pair the question falls at H count **59** or **60** respectively. This uses a retained earlier receipt selected after the second window.

The rule recovers the command and ordinary gap on all 30 short and 64 stable long releases. The same mark formula matches 188 reports in 89–104. **Fourteen U and W releases with continuing grants fail the eight-size check.** The five sampled sizes alone would admit their strips.

## How the comparison changes when grants continue

Here the apparatus supplies two possible drives. Either there are no further branch grants between the windows, or a block of eight ordinary P intakes carries grants at Y,Y,F,F after the first four closes, starting at intake 30. The second possibility is the [U and W protocol](../blind/README.md). We apply Mostaque's criterion again, with the extra histories included. The reader gets neither a drive label nor the preparation.

For each placement the [finite calculation](driven.py) starts all 64 pairs of cycle positions before 30 and advances them on the continuing schedule. It tries each command of size 0–3 and 24–27 after 48. The two eight-size windows starting at H counts 41 and 81 each lie outside the stable list for every such case. Thus the same P records select which calculation to use on this domain.

1. Ask P how often F paid on the eight matched intakes at H counts 58–65. Every short case gives seven, every long case eight. With neither this count nor a reading inside the gap, even both complete windows of Y receipts at F leave a short and a long command tied in some cases.
2. Keep two Y receipt bits at F, the first at offset 2 of the first window at P 662994 or offset 0 at P 1728332, the second at offset 0 of the second window for both. Together with the P totals and the intervening count, there are 506 distinct records at the first placement and 466 at the second. **Every one fixes the ordinary gap and all three extra payment counts.** No single fixed Y position out of the sixteen works on this full class.

After inference the replay verifies entry into the cycles and every S and F payment to P and Y payment to F on ordinary intakes 30–88. The fourteen continuing releases give all fourteen gaps and 28 additional X numbers and dates. All fourteen have long commands. The short alternatives on that drive are finite calculations. The totals over both drives are **108 gaps and 216 reports**. The comparisons reuse the short releases and some report dates overlap the earlier check.

This calibration assumes the two specified drives, matched original payments and the stated command menu. For example, permitting four issues would let two payments to F and one each to H and S mimic no command at all with one fewer ordinary turn in the three equations. No continuous duration follows.

## Replay

Run `python3 -IBS test_calibration.py` here. The tests verify archive digests, reconstruct the payments and check the rival forecasts. The [added acquisition](acquire.py) uses the original short-command apparatus with the second Y grant. In the [native environment](../../../../README.md#replay) run `python3 -IBu acquire.py` to compare both work orders with the six saved books. Their decompressed SHA-256 is `428723689db50541db10499926730af2d36f8551bc02041a9897c0fb9575a327`.

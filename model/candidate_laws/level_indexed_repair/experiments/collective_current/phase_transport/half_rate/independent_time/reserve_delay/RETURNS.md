# Two witnesses tell which reply A received first

**2a and 2b · Level-indexed repair v0.1.** A sends along two routes. W and X can recover which return came first at A from one local count each. When a change to the apparatus advances one count by one, the other count increases by one. Their sum gave the right order in **288 of 288 held-out releases**. The result concerns the order of recorded events. The final law remains open.

[First plan](RETURN_PLAN.md) · [Control plan](GATE_PLAN.md) · [Held-out plan](SUM_PLAN.md) · [Native releases](return_run.py) · [Reader](returns.py)

## 2a · What the three observers read

Use [opening 84](PLAN.md) on the complete Level 5 sphere and on both bounded Level 202 patches. An intake is a maximal run of receipts, numbered from one. The next issue closes the intake. Count initial issues separately. Each observer knows its own contacts.

| Role | Level 5 | Level 202 | Reading |
|---|---:|---:|---|
| A | 1937 | 65173 | Compare the first payment from D with the second from X |
| D | 2032 | 65178 | Reply to A after receiving enough to pay |
| X | 1576 | 65266 | Intake number $x$ containing the second payment from A |
| Y | 1583 | 65271 | Reply to X |
| W | 1942 | 65174 | Intake number $w$ containing the first payment from A |
| S | 1941 | 65171 | Fund W in the original preparation |
| C and Q | 2039 and 1993 | 65183 and 65163 | Vary the first payments into D |

A's first response pays D and then X. The reader matches each issue to its receipt by directed contact, ordinal and label mask. It checks the ordered chains A to D to A and A to X to Y to X to A. X has already paid A once at opening. These chains track comparisons. Other payers contribute too.

Call D early, joint or late according to whether D's return belongs to an earlier intake than X's, the same intake or a later one. Joint leaves the entry order to priority. A retains one unit and answers after each nonempty receiving visit here. Under [ordinary service](../../../../../../SPEC.md#opening-and-service), at most three units arrive and A can pay them all. Thus its successive intakes separate receiving visits. This argument would fail at the [initially empty D](README.md).

## 2b · Recover A's order from W and X

Keep D's intake priority A, C, Q. Try all six priorities at A. Start D empty or with one unit. Independently set C and Q early, normal or late by the [registered choices](RETURN_PLAN.md) of first door and funding. Nothing changes after release. With D's unit present its reply is early. Otherwise it takes the earlier of the two settings.

| Return at A | A intakes for D and X, S funded | A intakes for D and X, S empty | $(w,x)$ funded | $(w,x)$ empty | Sum |
|---|---|---|---|---|---:|
| Early | 2, 3 | 2, 3 | 2, 3 | 2, 3 | 5 |
| Joint | 2, 2 | 2, 2 | 3, 3 | 2, 4 | 6 |
| Late | 3, 2 | 4, 2 | 3, 4 | 2, 5 | 7 |

W and X can recover the sign of the difference of the intake numbers at A by computing **$w+x-6$**. They need no book from A, priority at A or report of S's funding. This is a retrospective reading within each release. The prediction across preparations was fixed before the last 288 releases.

**Original test.** With S funded, W reports early when A pays into W's second intake. X reports late when A is absent from X's third intake. The first rule is silent on joint versus late, the second on early versus joint. In fact for equal C and Q settings and empty D, W's entire prefix through the first issue closing intake two matches between joint and late. X's prefix through the first issue closing intake three matches between early and joint. The two bits together recover the order on all 324 releases.

**Control.** Remove S's unit, keeping D empty and C and Q both early or both normal. The original two bits both fire in the 18 joint cases. W's answer is now constant in all 36 controls. The original rule fails. The paired counts still sum to five for early and six for joint.

**Held-out test.** The 16 remaining settings at each of six priorities on three mounts include the previously unseen late case at empty S. With S empty, W waits for A's payment before replying. In the late case A receives X alone, pays W, receives W, then pays D. With S funded, A receives X and W in one intake and pays W and D in one response. In both cases two payments intervene between the tested receipts. The number of responses changes from one to two. Equal amounts of work leave that distinction open.

| Settled releases | Early | Joint | Late |
|---|---:|---:|---:|
| [S funded](returns.json.gz), initial test | 252 | 54 | 18 |
| [S empty](gate.json.gz), two calibration settings | 18 | 18 | 0 |
| [S empty](test.json.gz), remaining settings | 234 | 36 | 18 |

These counts exhaust the specified finite panel. The two patches repeat a design. The counts carry no sampling estimate for other preparations.

## Which interval is shared?

Suppose a score has the additive form $f(w)+g(x)$, increases with each count and takes the same value for a given class across both S settings. The joint and late rows imply respectively

$$
f(3)-f(2)=g(4)-g(3),\qquad f(3)-f(2)=g(5)-g(4).
$$

Hence the three classes are equally spaced in every such score, up to origin and positive unit. Each equality uses a separate comparison. The second was tested by the held-out late case. Additivity here is a choice of readout. The records alone also admit the increasing score $(w+x-4)^2$ with values 1, 4 and 9. A's own signed count of intervening issues gives $-1,0,2$. Recovering order does not calibrate proper time.

## Can longer local memory predict the first reply?

Compare both early with both normal at empty D and fixed A priority. In the [S-empty control](GATE_PLAN.md), **all four prefixes agree byte for byte** between the preparations. Use A through its first response, D through its first issue to A, X through its second payment to A and Y through its reply to X. Where X has priority over D, A's very next entry is from D in the early arm and X in the normal arm. This happens in nine paired comparisons. No deterministic predictor given only those four prefixes and that priority can always name the next payer, regardless of memory size. A reading from C or Q, knowledge of their settings or an additional timing record could separate the arms.

This check needs the control. With S funded, W can supply the next entry when W has priority. With S empty W's second issue to A follows receipt of A's first payment to W. That payment follows the first of the tested returns. In particular a rule requiring W's second issue before accepting X would violate this causal chain when X returns first. The test leaves other registration delays and influences from outside the four prefixes open.

## Replay

Run `python -IBS returns.py` here. For a fresh native replay use `python -IB return_run.py`, then the same command with `--gate` and with `--test`. The [reader](returns.py) verifies the SHA-256 of each decompressed archive. Keys give level, scan, priority permutation of X D W, D's initial holding and C and Q settings (0 early, 1 normal, 2 late). Each archive holds the first 32 entries at the seven named sites other than S, plus S in the empty-S runs. Each acquisition ran the full service kernel to settlement. No scheduler date enters the reading.

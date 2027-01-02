# What a buyer can learn from a refused payment

**2a · OW-03 and OW-30.** Buyer 65173 tries to pay twice. On one preparation the second payment fails. Reverse the phase on either side and it succeeds. A second buyer repeats the comparison on the other pair of signals. The same rule works on a complete Level 5 sphere. The extra grant measures when the buyer needs funding. The minimum investment to finish this entire short task loses the phase distinction.

[Registered prediction](PLAN.md) · [Free records](../../../independent_time/README.md) · [Purchases](jobs.json.gz) · [Follow-up](minimum.json.gz) · [Reader](read.py) · [Native run](acquire.py)

## One receipt sets the appointment

Use the three first or opposite launches f and o from the [wave fit](../FIT.md). Each time U receives from its primary payer, stop immediately after that intake. U is 65180 on the bounded Level 202 placement and 2034 on Level 5. Use appointments 1–6 and 1–4 respectively. The laboratory supplies the preparation, stop and schedule. Each buyer and appointment gets a separate copy. Neither a scheduler count nor a common physical time is needed.

| Pair | Supplier A, supplier B, buyer W on Level 202 | Same roles on Level 5 |
|---|---|---|
| Left and centre | 65266, 65178, 65173 | 1576, 2032, 1937 |
| Centre and right | 65180, 65158, 65157 | 2034, 2046, 2045 |

For example, take **off** at the first appointment. Give A one grant and B two. Ask A to pay twice and B four times. A pays other people. B pays W once and runs out before its fourth job. W pays once and **cannot pay again**. Give W a grant to pay B. Now B can finish, paying W, and W can pay a third time without help. On **fff**, A's second payment also goes to W, so W never needs help. On **oof**, B pays W twice up front and again W needs no help.

## Derive the price

Let $x,y$ be the first and second letters of the pair, o counted as one and f as zero. Complement both at even appointments. Replaying the initial balances, incoming payments and outgoing doors on the free books gives these inputs at each stop.

| Worker | Can spend | Payments in order |
|---|---:|---|
| A | $1+x$ | Pays W on job $2+x$, then every third |
| B | $1+y$ | Pays W on jobs 1 and 4 |
| W | 0 | Pays an outsider, B, then A |

A and B cannot pay each other. With the registered grants W receives $2-x+y$ before its turn. The cost of W's first two jobs is $x(1-y)$. If B had to wait, it then pays W once more. W's total top-up through its third job is $x$. Prepaying one more at B makes all second jobs affordable and leaves the same total at W. That extra grant counts in the bill.

Across the eight launches and both scans there are 320 buyer appointments. **80** need a second-job grant and **zero** do with the extra prepayment. Across two consecutive odd and even stops, W needs one grant for two jobs exactly on opposite launches. For three jobs every pair needs one. These are 640 purchases with all nine completed transfers checked at both ends.

## How little can the same work cost?

In a follow-up omit all prepayments. Cover a refusal with one grant wherever it occurs, except that B's fourth job can wait until W has paid twice. This one rule attains the minimum for any order, with no launch information. All 320 follow-ups cost $3-y$ with or without W's third job. Across complementary appointments the total is always **five**.

**Proof.** Only these three workers may issue, with the exact job counts above and any nonnegative external grants. B can receive just once, so needs at least $2-y$ grants. If B gets exactly this much, its fourth job must wait for W's second. Before then W has just one payment from B. W needs another grant or a payment from A. A can pay W within two jobs only at $x=0$, when A needs a grant to do so. Thus at least one further grant is necessary. The recorded policy spends $1-x$ at A, $2-y$ at B and $x$ at W. B's final payment then funds W's optional third. This proves the bound for this workload. Other jobs or outside replies change the question.

## Compare with observers on untouched copies

Take W's second-job grant at appointment 2 minus that at 1, using the original prepayments. The difference is $y-x$ in first-appointment letters. Add 50 on the first arm and 62 on the second. The results agree with [two later local credit counts](../correlation/README.md) at intakes 34 and 42 in **32 of 32** comparisons on Level 202. This is a retrospective comparison with known reference counts, including repeat scans. The unaltered rule gives **0 of 32** at the corresponding Level 5 appointments. The early buying test transfers between these two preparations. The later clock calibration fails to transfer.

A [different joint purchase](../suppliers/README.md) measures the same directed shortages on one copy. In both experiments the result depends on permitted jobs. Even a minimum price needs a physical link to the energy of an identified free excitation. The [calendar comparison](../dates/README.md) provides common intervals under a timing assumption. A calibrated rest energy and independent phase advance at nonzero wave number remain open.

Run `python3 -IBS read.py` here. In the native environment, `python3 -IB acquire.py` reproduces both decompressed archives and checks all untouched continuations against the original books.

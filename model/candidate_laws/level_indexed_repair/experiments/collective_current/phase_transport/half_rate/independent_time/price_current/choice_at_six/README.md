# Wait one more payment before asking

**2a · OW-03 · Level-indexed repair v0.1.** Moving the first request from P5 to P6 preserves both answers on **37 of 37** occupied openings. C's two tickets still distinguish the five matched preparations. This gives a finite lower bound of 28 distinguishable states even when the proposed common step can forget information.

[Plan before the native run](PLAN.md) · [Books and tickets](six.json.gz) · [Acquisition](acquire.py) · [Checker](check.py) · [Original five preparations](../../CHOICE_PRICE.md)

**Audit of the delay.** On those 37 occupied openings all 166 balances and next doors have already returned at P6. Repeating the same requests checks that the implementation gives the same answer. On the five slower openings, delaying the choice changes which appointment C can pay at. The [return check](return_check/README.md) separates these controls and tests the vacancies independently.

## What U can read

Repeat the [two choices](../../JOINT_CHOICES.md) on the two bounded Level 202 placements in ordinary priority. Use the 37 openings in which U (65180) passively sees 1010 from P5 through S6. Repeat each with the resident at Y (65163) omitted. P and S mean receipts at U from 65157 and 65171 respectively, numbered on each contact. Each appointment follows the whole intake. No extra grants enter the choices.

* **X.** At P6, S6, P7 and S7 give U then C (65183) one opportunity each to pay. Did C's presence in the intake change from S6 to S7?
* **Y.** On another copy repeat the first exchange. Skip S6. At P7 give U then S one opportunity each. Did C pay in U's P8 intake?

A seven-station calculation predicted that delaying the choices would leave the occupied answers unchanged. Both placements give the same 14, 2, 4 and 17 answers of 11, 10, 01 and 00, respectively. Each opening matches its own P5 result. Reversing the two offers at every X appointment reproduces U's passive book through S10 on every occupied opening. Among the vacancies only 15 and 29 give 00. The other 35 give 01. The placements repeat a design.

## What the recipients add

Keep the two C offers at P6 and P7 in X. Each successful ticket below gives the recipient, C's issue ordinal and that recipient's receipt ordinal. The original preparation, price probe and untouched books match the earlier archive on the four openings and their blanks. As predicted, each successful ordinal in this table advances by three from its P5 counterpart.

| Preparation | U's pair | C at P6 | C at P7 |
|---|---|---|---|
| Paid 0 | 11 | 65176, 17, 18 | 65178, 21, 20 |
| Paid 3 | 10 | 65176, 17, 18 | 65176, 20, 21 |
| Paid 5 | 01 | 65176, 17, 17 | 65176, 20, 21 |
| Paid 6 | 00 | 65176, 17, 18 | Refusal |
| Blank 3 | 01 | 65176, 17, 17 | 65176, 20, 20 |

U alone gets four different pairs. The two C tickets together give five distinct reports, even without using U's pair.

## A forward-only memory bound

Suppose one autonomous step carries a complete description from one [passive work question](../../BETWEEN_JOBS.md) to the next. A fixed detector must give the certain number of jobs. A fixed continuation at P6 must also account for the tickets. Include all information needed to make those predictions. Supplying preparation-specific information later would change the question.

Take positions 0 through 3 starting at P5 for each of the five preparations. All have the sixteen-mark passive word 2010 repeated four times. Add positions 0 through 7 of a sixth preparation, occupied opening 1, with 20201010 repeated twice.

* For 338 of the 378 pairs of positions, some **common forward delay** within the measured words gives different certain job counts. The checker exhibits the distinction by scanning both suffixes together.
* The other 40 pairs have distinct quiet preparations at the same position $j$. Wait $4-j$ steps to P6 and ask X. The two tickets separate every such pair. Even after discarding every ticket number, the [second and fifth payers](return_check/README.md#what-the-intervention-tests) on C’s new receipts under X give five different answers.

Every pair therefore admits a fixed experiment with different certain answers. Quantum supports must be orthogonal, since the effect for one answer has eigenvalue one on one support and zero on the other. Classical states must likewise be distinct. **At least 28 directions or states** are required. This argument never runs the step backwards. It uses the extra eight passive readings and the delayed tickets. A model that can import the distinctions from outside need not store them locally.

The step counts successive recorded questions. Assigning equal physical durations to those steps would be another assumption. There is no energy measurement of the apparatus or identification of a free particle clock here.

Run `python3 -IBS check.py` here. With the native dependencies, `python3 -IB acquire.py` repeats the acquisitions and checks the decompressed archive byte for byte.

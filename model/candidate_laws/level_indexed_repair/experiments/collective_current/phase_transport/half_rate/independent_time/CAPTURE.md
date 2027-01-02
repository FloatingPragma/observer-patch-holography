# One pulse saves one grant, two save two

**2a and 2b · OW-03 and OW-30 · Level-indexed repair v0.1.** U records a recurring signal, then witnesses a purchase. Three neighbouring buyers need **2, 1, 1 and 0** new grants for the same output after the reference, early, late and double launches. They finish with identical ready doors and holdings. With one conversion from work to frequency, their measured savings predict the two sampled rates. Restoring all seven buyers costs 29 grants on every arm. **The boundary of the measurement matters.**

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=capture) · [Native purchases](capture.json.gz) · [Full restoration](capture_all.json.gz) · [Reader](capture.py) · [Later launches and travel times](LATE_CAPTURE.md) · [Independent funding control](CROSSED.md)

## The question for the observers

At U's fifth receipt from P, can C pay U on its sixteenth outgoing job? How much additional funding lets the three buyers finish the job and recover the same ability to pay again? A payment at U advances only U's receipt count. The apparatus supplies the opportunity to do the comparison. It neither resets a door nor chooses a payment according to the launch.

Use opening 3 and the [twelve pulse instructions](TURN_PAIR.md). X can pay H on its own receipt $3n$, after which H can pay V. There are no launch grants. After the last attempt the signal evolves freely until the measurement. The two single examples launch at X's ninth or twelfth receipt. The double uses both. The [station table](RETURN_PATH.md) includes all seven observers. On either bounded Level 202 placement they are U 65180, C 65183, X 65176, H 65165, V 65166, Y 65163 and D 65178. U's two clock payers are P 65157 and S 65171.

[Asking X alone](PHASE_PRICE.md) prices two phases on two copies. Here X and D both pay C **in one run at one mark**. Let $P_k$ be the $k$th receipt from P at U. Close that intake and pause the other buyers. Give a buyer one grant only after a refusal, then retry.

1. X pays once, D twice.
2. C continues until its $(3k+1)$th issue counting from release. That issue reaches U as its $3k$th receipt.
3. X pays twice more and D once more. All three fail a further unfunded request.

| Launch at X | P5 grants to C, D | P6 grants to C, D | Total at either stop | Saved |
|---|---|---|---:|---:|
| None | 1, 1 | 1, 1 | 2 | 0 |
| 9 | 0, 1 | 1, 0 | 1 | 1 |
| 12 | 1, 0 | 0, 1 | 1 | 1 |
| 9 and 12 | 0, 0 | 0, 0 | 0 | 2 |

X requires no grant. The same total with opposite grant recipients distinguishes the phases of the two single launches. This works for any weighting of those two preparations. Anyone keeping both receipts can compute both answers. A classical two-bit description still works. There is no derivation of incompatible quantum measurements or their probabilities here.

## Why these prices are minimal

Let $a$ indicate a successful launch with $n$ of the same parity as $k$ and $b$ a successful one of the other parity. The buyer needs no such label. The [reader](capture.py) reconstructs each starting capacity from the opening, receipts and previous issues and compares every refusal with it. On these records the following counts result.

| Buyer | Prior issues | Initially spendable at stop | New receipts from the other two | Required new issues | Grants |
|---|---:|---:|---:|---:|---:|
| X | $3k-3$ | $2+a$ | $1-a$ | 3 | 0 |
| D | $3k-1$ | $1+b$ | 1 | 3 | $1-b$ |
| C | $3k-2+a$ | 0 | 2 | $3-a$ | $1-a$ |

Each issue consumes one available unit. For each buyer subtract its starting capacity and the incoming payments from the required jobs. These are lower bounds for the specified job with other buyers held. The receipts attain all three bounds at once. All three finish with one resident. At fixed $k$ each has the same outgoing sequence from the opening and hence the same next door. The extra payments **leaving the three** match by sender, recipient, door and sender ordinal. Receipt ordinals at the destinations can differ. At $P_5$ D's 17th issue is Y's 15th or 16th receipt. C's payment to U matches at both ends. [The two funding dates](ADVANCE_PRICE.md) test this distinction directly. Identical capacity for future unmarked jobs follows by induction on the [service rule](../../../../../service.c) given the same subsequent inputs. The buyers can remember different histories.

The comparison holds on **432** purchases. Each of two Level 202 placements uses $P_5$ through $P_9$, the complete Level 5 sphere uses $P_5,P_6$. Use twelve instructions and three receipt priorities in each case. All placements repeat a design. Each appointment uses a separate continuation. Summing the savings over successive stops would count different copies.

On the third priority the exterior payer at X and at D comes last in its own intake. X selects the next final-slot receipt after issue $3k-3$ and D after issue $3k-1$. These local choices agree with the stops in all 144 cases. For the other priorities the laboratory uses U's stop. Even on the third priority the laboratory supplies permission to make the purchase. Within each mounting and appointment P has the same signed record through the stop for every launch.

## Where did the saving come from?

On a copy extend the three-buyer job with three issues each at U and V. U now needs $a$ grants and V needs $2+b$. The total becomes four. These two extra buyers can end on different doors. A stronger comparison restores **all seven**.

For each buyer choose the first outgoing ordinal at least $3k+12$ whose payment leaves the seven. For C, which has no such door, take the first such ordinal paying U, then one full turn more. This fixes a target per buyer independently of the launch. The extra turn at C lets the laboratory pay the earlier local bill within the overall allowance. Keep the other four waiting through the original three-buyer sale. Then admit the remainder of the following totals and give each unfinished buyer one opportunity per pass, in table order.

| Buyer | U | C | X | H | V | Y | D |
|---|---:|---:|---:|---:|---:|---:|---:|
| Full allowance including the initial purchase | 6 | 3 | 4 | 7 | 1 | 7 | 1 |

The [recorded continuations](capture_all.json.gz) check that every buyer reaches its target. An additional unfunded job fails at all seven. For fixed targets every outgoing count and hence every internal receipt is fixed. The balance argument above now applies to each of the seven. All end with one resident. With smaller grants at any one of them the required issues would exhaust its available payments first. The allowances are therefore attained minima, even though we supplied the upper bounds in advance. The second stage costs **27, 28, 28 or 29** after a local bill of 2, 1, 1 or 0. All 432 complete bills are 29.

This is compatible with a local concentration of available work and a compensating deficit nearby. A different reading assigns the measured energy to a timing difference in the supply of work. The two agree on these purchases. The [independent load control](CROSSED.md) separates a change of total funding from a change of pulse.

## What the measurement establishes

For the three buyers, count one grant at C and one at D in the same unit. This is a calibration. The experiment measures a common output and restoration at both sites, without independently determining a ratio of physical energies for grants supplied at different sites. [Use one pulse as the frequency calibration](LATE_CAPTURE.md) and test the other launches at later stops. [Two signed currents](JOINT_CURRENT.md) give an additional comparison of the phase.

The remaining distinction for OW-03 is whether the three-buyer saving measures the rest energy of an identified free excitation. A discriminating test would carry the signal to a separately calibrated catch, keep its local work after the compensating supply has passed, and predict its frequency there. We have no basis yet to assign the [511 keV capture scale](../../../../particle_identification/energy/rest_pair/README.md) to the three-buyer saving.

Run `python3 -IBS capture.py` here. Add `--native` and omit `-S` to reacquire the two archives. Each record stores the placement, priority and plan, the cuts, and eleven unprobed books through settlement. A cut stores the lengths just before the sale and the logs and books after it. All three buyers' jobs have both books. For outlets outside the eleven in the longer controls the native ticket supplies both ordinals. The reader checks the door and sender and the recipient book wherever present.

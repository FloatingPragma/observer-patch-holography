# Exactly which clock readings survive?

**2a and 2b · Level-indexed repair v0.1 · Complete Level 0.** The final law remains open. Observer 3 uses only successive priority slots on incoming payments. With a continuously paying neighbour the books fix the number of whole turns. They leave two free phases. Even measuring every transition does not fix them.

## The missing comparison

Keep the ordinary intake order at 3. Slots 0, 1 and 2 receive payments from 0, 6 and 12 respectively. Give one neighbour a single opening deposit. Between consecutive receipts from that neighbour, include the first slot and omit the terminal repetition. For example, 201 represents steps from 2 to 0 to 1 and back to 2. A word of one digit means two consecutive receipts from the same slot.

| Seed | Supplied slot | Words and occurrences | Independent equations accumulated |
|---|---:|---|---:|
| 63430 | 1 | 1 × 8137, 10 × 5868, 12 × 5130, 120 × 4864 | 4 |
| 63436 | 0 | 0 × 5340, 02 × 8164, 01 × 8163, 012 × 1666 | 6 |
| 63444 | 2 | 2 × 7029, 20 × 6975, 21 × 6238, 201 × 3757 | 7 |

The [plan](PHASE_PLAN.md) predicted the four words and the last independent equation before the third release. The other eight openings where 3 has a continuously paying neighbour yield only equations already in this table. Those are retrospective checks. Use only the interval guaranteed by initial funding.

## What any fixed positive price on consecutive slots must read

Let $p_{ab}$ be the increment for receiving slot $b$ immediately after slot $a$ on the receipt subsequence. Require that a full turn of a continuously supplied payer cost one on all three openings. The one-digit words force $p_{aa}=1$. All pairs occur, forcing $p_{ab}+p_{ba}=1$ for distinct slots. The remaining equation is $p_{01}+p_{12}+p_{20}=1$. No other linear restriction follows from the measured turns.

Put $\phi_0=0$, $\phi_1=p_{01}$ and $\phi_2=p_{02}$. The pair and triple equations give $p_{12}=\phi_2-\phi_1$. With positivity this proves necessity of

$$
0<\phi_1<\phi_2<1,\qquad
p_{ab}=\mathbf1_{b\le a}+\phi_b-\phi_a.
$$

Conversely every such choice works. Each observed word has exactly one nonincrease when its first slot is appended. The phase differences telescope. This proves sufficiency even for further groups that contain a common payer and respect priority order.

For an arbitrary interval with $k$ nonincreases, clocks in this class agree exactly on $k$ if the endpoint slots agree. Otherwise their possible readings fill $(k,k+1)$ for increasing endpoints or $(k-1,k)$ for decreasing ones. Every interior value can be attained by placing the two free phases in order. The discrepancy on a long interval stays below a turn regardless of length.

**Direct example.** At credits 4 and 5 on 63444 the receiver read 2 then 0. Phases $(0,1/3,2/3)$ assign the gap one third of a turn. Phases $(0,1/4,3/4)$ assign it one quarter. Both agree on every full turn above. A further experiment must compare a different operation between distinct slots, or supply an independently justified phase rule, to distinguish these readings. The result calibrates a class of counters against payments. Proper duration is still open.

[Exact reader and SHA-256](phase.py) · [Native replay](opening.py) · [Common source measurements](README.md)

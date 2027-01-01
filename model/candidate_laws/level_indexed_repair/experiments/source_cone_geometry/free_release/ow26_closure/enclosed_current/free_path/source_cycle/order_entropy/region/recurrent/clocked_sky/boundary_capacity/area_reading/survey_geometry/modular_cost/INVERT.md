# Recovering the program probabilities from single reports

**2a and 2b.** With the 54 continuing openings equally represented, the [420 first-door reports](PHASE.md#two-sufficient-measurements-for-the-whole-menu) determine the whole conditional program law whenever all six programs have positive probability at every opening. Even a rival allowing zeros must agree. This gives the inside entropy rate and missed share without the path means or an opening label on each report. It uses the exact distribution of one report. The order of successive reports can be discarded.

At opening $s$, draw independently each round with the same probabilities $q_{sa}$ over the supplied six programs. The opening stays fixed. Write $f(s,a,b)$ for 0's first door and the six signed-entry counts for the first questions from 33, 7 and 65 in round $a$ followed by $b$. A report can depend on $b$ because an interval can run over the cut. If $p_r$ is its pooled probability, then

$$
54 p_r=\sum_{s,a,b:f(s,a,b)=r} q_{sa}q_{sb}.
$$

**A weaker condition observers can check.** It suffices that 27 particular bins have positive probability. Keep the whole distribution for inversion. For first door index 0 the nine required six-count words are

```
141213 111415 341414 154511 444514 441433 131523 441434 443214
```

For index 1 rotate each word two digits to the right, and for index 2 rotate four digits to the right. Each digit is a separate count. For each bin intersect the sets $\{(s,a),(s,b)\}$ over all producing triples. Positive bin probability makes every conditional probability in that intersection positive. The union for each door has 14 elements. These are the only allowed divisors below.

## Exact reconstruction

For each door lift the 18 openings to 378 symmetric product coordinates $z_{sab}=q_{sa}q_{sb}$. Start with 140 report equations as above and the 18 equations $\sum_{a,b}z_{sab}=1$. Keep ordered multiplicities. Reduce each marginal $\sum_b z_{sab}=q_{sa}$ and individual product against the row space. A zero remainder on variable columns means the right sides determine the reading.

At each pass append the following equations using the values already determined.

* If both probabilities are known, set the product to their product.
* If the product and one factor are known and that factor is an allowed divisor, set the other marginal to the quotient.
* If a square is known, set its marginal to the nonnegative square root.

[Exact elimination](invert.py) gives the same counts separately at each door.

| Pass | Rank in product coordinates | Known probabilities out of 108 |
|---:|---:|---:|
| 1 | 155 | 49 |
| 2 | 253 | 67 |
| 3 | 283 | 89 |
| 4 | 339 | 90 |
| 5 | 344 | 101 |
| 6 | 369 | 108 |

The coefficient rows and all tests for which rows to append depend only on the report map and the listed bins. The probabilities enter only on the right. Every compatible law has to give each appended value, by induction. This proves uniqueness for real probabilities. The replay additionally reconstructs a nonuniform rational example exactly. Run `python3 -IBS invert.py` here to verify the table against the measured [rounds](ROUNDS.md).

## A boundary ambiguity

Without a positivity condition even the missed share can be ambiguous. Take $A$ late 33 and $B$ early 7. The entries are conditional probabilities in units of $1/24$. At all other openings keep the fair six-way draw.

| Opening | First law $A,B$ | Second law $A,B$ | Each other program under either law |
|---|---|---|---:|
| 0000 | 13, 11 | 11, 13 | 0 |
| 0212 | 4, 4 | 6, 2 | 4 |

The unconditional program frequencies agree. At 0000 the two mixed products stay fixed. The $AA$ report loses $1/12$ and the $BB$ report gains $1/12$ before pooling. At 0212 the report depends only on the current program. Programs $A,B$ give those same respective reports, cancelling the changes.

The missed bits at 0000 are 0 and 1, while both at 0212 are 0. Thus the second law increases the missed share by $1/648$. At 0000 the two distinct inside outcomes exchange probabilities. At 0212 each of $A,B$ has its own inside outcome. Redistributing their probabilities from $(1/6,1/6)$ to $(1/4,1/12)$ changes the pooled mean of the conditional entropies, hence the entropy rate, by $-\ln(27/16)/648$ nats per round. This comparison changes some numbered path means.

Two consecutive reports separate these laws. Both have first door 0 in the event of interest. The counts 114413 followed by 451113 come from $ABA$ at 0000 and cannot occur at 0212. The pooled probability drops by $143/373248$. Mixing each conditional law with a vanishing positive fraction of fair draws makes all programs positive while the single-report laws approach one another and the missed-share difference tends to $1/648$. Exact inversion therefore gives no uniform accuracy guarantee near a loss of support.

**Control with fixed paths.** At 0100 always choose early 7 and at 0102 always choose late 7. Compare with the assignments exchanged, keeping all other openings fair. The replay verifies equality of the pooled report laws and all 87 numbered path means by buyer. This time the missed share agrees too. Even retaining these work means can leave the conditional program law undetermined.

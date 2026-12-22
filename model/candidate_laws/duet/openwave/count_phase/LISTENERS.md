# Can another home recover the phase after cancellation?

**Two later listeners can recover the same surviving sector from neutral payments.** Its probability is half the earlier binary tag probability. This gives another way to recover the two phase increments from an ensemble of trips even if the terminal tags are hidden. The proof uses the native Duet rule after the [guided comparison](README.md). The final law remains open.

The archive contains just the first follow-up question at each endpoint and any intervening offers. The longer readings below are predictions. They extend the [two later clocks](../radar/AFTER_PAIR.md) to a triplet signal, a varying number of approvals and two independent readers of the same endpoint.

[Readers and thresholds](follow.py) · [Stationary factors](stationary.py) · [Checks](test_records.py)

## 1 · Substrate

All travel on 0–4 has been refunded. The final 0–1 contact writes one edge. The two marks disappear and two additional reserve halves become transferable. There are five spare halves altogether, all loads are single and the lone edge is stable on all incident faces. From here on no hand changes home. Resume the free lottery.

A sharp terminal tag 1 or 2 at 1 leaves the triplet T. A tag 0 or 3 leaves equal weights on a ground and an upper component. All subsequent operations preserve T and the upper doublet D at each home. For every joint record, even one selected by later payments, the final trace kills cross terms between the blocks. Hence the future statistics admit a single shared sector label at 1. Its probability conditional on the delay reading and launch sign is

$$
 \Pr(D_1\mid n,k,s)=\tfrac12\Pr(G=1\mid n,k,s).
$$

This equality uses an unobserved variable to calculate a distribution. Neither listener is handed the label. Two correct classifications of the same label carry one draw. Their errors need not be independent.

## 2a · Observer measurements and effective fields

### What was actually recorded

The first subsequent question at 1 has incoming reserve four, regardless of earlier disjoint offers. Count its answer including partner waits. The native ready probability is $a=(e^{-4/16}+e^{(\gamma-4)/16})/2=0.84802646$ given $G=1$ and $b=e^{-3/16}=0.82902912$ given $G=0$. Thus the entire terminal contrast is multiplied by only $a-b=0.01899735$.

| Sample | Ready among $G=0$ | Ready among $G=1$ | Total | Expected given tags | Lower tail |
| --- | ---: | ---: | ---: | ---: | ---: |
| Reserved | 155 / 191 | 258 / 321 | 413 | 430.56 | 0.02159 |
| All | 566 / 715 | 1,121 / 1,333 | 1,687 | 1,723.18 | 0.01639 |

The conditional tail sums the convolution of the two indicated binomials. Both rows use the same archive and the first is contained in the second. These are exploratory checks without a multiple-test correction. The low count persists after regenerating the native records. It warrants a fresh replication. Predicting from the training clock instead of the observed tags gives 430.73 expected on the reserved trials and only 0.032 nats gain over using the training tag frequency. There is little discrimination here.

### Does the deficit repeat without the guided route?

Use the [6,144 free trips](../free_age/release.py) as a separate detector check. These records have already been studied, including the [739 excited answers](../free_age/README.md#which-conclusions-travel). The terminal contact and receiver are the same. Motion, retry history and the mix of terminal tags differ. For each incoming price $h$ in half units, multiply the two conditional probabilities above by $e^{(8-h)/32}$. Sum independent binomial counts conditional on recorded tags and prices. Keep both tails inclusive.

| Half units | Ready among $G=0$ | Ready among $G=1$ | Total | Expected | Lower tail | Upper tail |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | 110 / 123 | 711 / 792 | 821 | 798.16 | 0.99114 | 0.01173 |
| 8 | 467 / 553 | 3,592 / 4,245 | 4,059 | 4,058.33 | 0.51690 | 0.49905 |
| 9 | 47 / 61 | 300 / 352 | 347 | 338.34 | 0.88052 | 0.14788 |
| 10 | 2 / 2 | 12 / 16 | 14 | 14.30 | 0.52180 | 0.69607 |
| All | 626 / 739 | 4,615 / 5,405 | 5,241 | 5,209.13 | 0.87534 | 0.13218 |

At the matched price of eight halves the free archive shows no such deficit. The seven-half group gives an excess. The groups, tails and choice of check are exploratory. Pooling the samples would obscure both deviations. A new guided sample with frozen endpoints would test the earlier shortfall directly.

### Two finite decisions on freely offered events

Neither 2 nor 5 participates in the guided history. Both start at the floor. At either home $j$ the first personal record is already after the stop. Use the local list in order. Select reserve offers from 1 to $j$ on which $j$ itself approves. A joint approval depends on 1's answer. At each qualifying offer, conditional on the past and the listener's own ready answer, the following bounds apply.

| Reader | Additional condition | Success | T at most | D at least | Call D from |
| --- | --- | --- | ---: | ---: | ---: |
| Paid receipt | Incoming donor price seven halves | Half received | $e^{-2.5/16}$ | $e^{(\gamma-3.5)/16}$ | 930 of 1,024 |
| Local balance | Listener has at least three spare halves | No wait, including empty donor | $e^{-2/16}$ | $e^{(\gamma-4)/16}$ | 7,380 of 8,192 |

The second reader uses neither incoming price. Update its net receipts by one per transfer in either direction. If it holds at least three halves then 1 can have at most two spares. For both readers the condition is known without using 1's present answer. T's upper bound uses the higher triplet score, D's lower bound uses the highest possible price. Partners' intervening questions and waits need no independence assumption.

Every arrangement of the five spare halves communicates with every other by ordinary funded comparisons. A path through any prescribed sequence of transfers has a positive lower bound at this finite budget, uniformly over hand histories. Thus both conditions recur and both readers finish almost surely. These are numbers of qualifying questions. The elapsed cost in local questions can be much larger.

Couple the successive success bits to uniforms, using the conditional probability at each retained question. On T their sum is dominated by the binomial with the T bound. On D it dominates the binomial with the D bound. The larger one-sided error is below $3\times10^{-7}$ for paid receipts and $8\times10^{-8}$ for local balance. A union bound doubles each for agreement at both homes. Neither bound includes any approximation of the preceding trip probability. For one listener with error at most $\epsilon$,

$$
 \left|\Pr(\text{call D}\mid n,k,s)-\tfrac12\Pr(G=1\mid n,k,s)\right|\le\epsilon .
$$

Increasing the sample sizes with a fixed interior decision fraction drives this error to zero. On exact limiting probabilities the constant factor cancels from the [frequency recurrence](INVERSE.md#the-finite-inversion). A finite noisy sample needs a separate error analysis for that inversion. The classification error alone cannot supply it.

## 2b · Observer comparison

### A reading using just ticks and receipts

For any all-single settled L0 history with stable faces, fix the total spare halves $H$ and a sector at each home. Let $a_i$ be the equilibrium mean approval at floor price conditional on that sector. Write $z=e^{-1/32}$. The [settled weight](../CIRCULATION.md#3--stationary-reciprocity-for-all-settled-hands) and [one-history argument](../OUTSIDE_WORK.md#2a--why-one-history-gives-the-frequency) give uniform allocations of the halves and a product hand weight proportional to $e^{-G/16}$ restricted to each block, with $G$ here the hand score operator. Thus

$$
 a_T=\frac{3e^{-3/16}}{1+2e^{-1/16}},\qquad a_D=e^{(\gamma-3)/16}.
$$

Conditional on $r$ spare halves at a home, ready answers on load or face questions have limiting fraction $a_i z^r$. In particular the ratio for consecutive holdings at the same home recovers $z$ without first identifying the sector, provided both holdings occur. This extends the [upper calibration](README.md#how-much-does-one-half-change-a-separate-hand) as a limit. The earlier binomial error calculation requires the upper preparation.

For $Z=\binom{H+19}{19}$ define

$$
 B=Z^{-1}\sum_{r=0}^H\binom{H-r+18}{18}z^r,\qquad
 C=Z^{-1}\sum_{r=1}^H r\binom{H-r+17}{17}z^r .
$$

The first sum counts holdings at one home. The second counts every split of $r$ halves between a specified donor and listener that leaves at least one with the donor. For each such split joint readiness contributes $a_i a_j z^r$. An oriented reserve question has lottery probability $1/600$. A question of the listener has probability $11/80$. Dividing the two long-run counts cancels the listener's factor. For any incident donor $i$ and listener $j$,

$$
 \frac{\#(i\to j\text{ payments})}{\#(j\text{ ready ticks})}
 \ \longrightarrow\ \frac{2C}{165 B}\,a_i .
$$

Both sums are on $j$'s list. For the almost-sure limit apply the bounded single-history argument to the indicators of receipt and readiness at each local question. The denominator has positive limiting frequency. There are finitely many ordered contacts, so the limits hold jointly. No global clock is observed.

With $H=5$, listeners 2 and 5 each infer the same rate from 1, either 0.00210475 or 0.00237879 receipts per personal ready tick. A changed sector at 1 changes both receipt rates. At fixed $H$ and local sector it leaves the listener's own limiting ready fraction $a_j B$ unchanged. Each listener can therefore receive a signal without a change of that clock rate. Changing a remote sector can still alter [ordered return statistics](../radar/REVERSAL.md).

The [comparison between repeated meetings](RATES.md) extends the result to different budgets and bounds which clocks built from one contact can respond to a distant source. The final edge and reserve history, local gate and continued sector memory explain these responses. An independent proper-time comparison, a range and focusing of a separate probe remain open. No static gravitational lapse or source mass is inferred from this signal.

# Two counts separate the payment from the clock

The clock and payment inference is conditional on the supplied [Cycle](../../duet_cycle/README.md) packet, Born probabilities and hand updates.

**All twenty homes read all 33 payments.** For each preparation an independent recipient spent the predicted extra amount. The local rates and payments together predicted 99 later collection frequencies at home 13. The controls missed 61 and 89 of them.

[Plan](PLAN.md) · [Repair and collection](run.py) · [Measurement](reader.py) · [Independent checks](check.py) · [Published counts](releases.gz)

This uses the bare [Duet Cycle](../../duet_cycle/README.md) control in [Watch](../README.md), with a supplied detector for each slot. Work is in reserve halves. The relation between local scattering and work is a design choice of Cycle. The final law remains open.

## 1 · Substrate

Each preparation starts with four disjoint pairs of loads 2 and 0, singles elsewhere, blank seams and six to fourteen reserve halves per home before funding. Use the [aimed hands](../../duet_cycle/drain.py) for those four transfers. A strict repair exchanges the two holdings, so on a paired sender the initial payment belongs at its partner. Ten copies start with different funding addresses. All run the strict comparisons, including waits. After settlement and debit each copy has the same price profile. Every home then has an upper hand. The declarations of the graph, launch and detector remain fixed.

## 2a · Observer measurements and effective fields

### Two exchanges suffice at the level of probabilities

A sender uses two contacts with amplitudes $+1/\sqrt2$ and $-1/\sqrt2$. After the first reflection the signs reverse. After the exchange, home $i$ receives one of those amplitudes in its incoming contact. Let $p_i$ be the local probability of ready, $w$ the payment and

$$
\theta_i=p_i w/64,\quad b_i=\sin^2(\theta_i/2),\quad
h_i=p_i^2\,\mathrm{sinc}(\theta_i),\quad c_i=2h_i/3.
$$

The [reflection](../../duet_cycle/READINGS.md) sends amplitude of magnitude $c_i/\sqrt2$ along each of the two new contacts. The other illuminated home cannot contribute to either of those addressed slots. At $i$ the amplitude left on the odd idle slot has magnitude $\sqrt{c_i b_i}$. The two receiving neighbours report the forward counts and $i$ reports the odd count. Divide both by **all** releases. Ten launches illuminate every home once.

$$
 F_i=c_i^2,\qquad O_i=c_i b_i,\qquad
 \theta_i=2\arcsin\sqrt{O_i/\sqrt{F_i}},\qquad
 p_i=\sqrt{\frac{3\sqrt{F_i}}{2\,\mathrm{sinc}(\theta_i)}},\qquad
 w=64\theta_i/p_i .
$$

This inversion uses $p_i>0$ and $0\le\theta_i\le1/2$. It needs no uniform background. A single release gives one detector outcome. These are measurements from repeated preparations.

### Precision and what was withheld

The [reader](reader.py) sees only the early slot counts and public apparatus. It uses exact binomial intervals for each fraction, taking the lower numerator and upper denominator for a lower ratio and conversely for an upper ratio. Sinc decreases on the allowed interval. The widest continuous intervals had widths 1.012 halves and 0.00344 in ready probability, rounded up. Each payment interval contained exactly one allowed integer on its own. Each rate interval also picked out a single price under the Rate rule $-64\log(p_i/p_{\max})\in\{0,1,\ldots\}$, where $p_{\max}=\exp((\sqrt5-3)/32)$. No home needed the answer of a second illuminated home to break a tie.

The 660 forecasts for stationary ready fractions agreed with 768 separate questions per home and preparation. The [check](check.py) also withholds the later collections and the offers until all predictions are fixed. Each of 1,320 early, 660 stationary and 99 later proportions uses tail probability $0.01/20000$ on each side. The union bound gives at least 99% simultaneous coverage under the stated independent sampling within each proportion. Prices can combine an incident writing and spare funds. The inversion recovers their sum in price units.

## 2b · Shared readings

Home 1 sends on its contacts to 0 and 2. At 17 exchanges one independent collection determines who can spend. At that address make offers to the same neighbour through the first empty reserve on two copies, one just after debit without the credit, the other after collection. Waits are retained. The difference in accepted offers agreed with the 20 local predictions on each of 33 preparations. This comparison uses replicas. A lone recipient with an unknown initial balance cannot infer the change from the final balance alone.

For a separate forecast let $V$ put each home into its [local direction](../../duet_cycle/READINGS.md), $S$ exchange slots, $D=V^* S V$ and $a_n=V^* x_n$ for the packet $x_n$. From $x_{n+1}=2SVa_n-Sx_n$ and $S^2=I$,

$$
a_{n+1}=2D a_n-a_{n-1},\qquad
x_{n+2}=x_n+2 S V a_{n+1}-2V a_n .
$$

The reader propagates twenty scalars from $a_0=0$ and the two first arrivals. It needs only the five slots at 13 for the second recurrence. The release code evolves all hundred slots instead. Home 13 reports 65,536 trials per stop and preparation.

| Rates and payment used to predict collection at 13 | Misses at 17 | At 43 | At 123 | Inside the interval |
| --- | ---: | ---: | ---: | ---: |
| Inferred local rates and payment | 0 | 0 | 0 | 99 |
| Local rates with zero payment | 20 | 20 | 21 | 38 |
| Mean rate with the payment | 29 | 29 | 31 | 10 |

The last column retains every tie. A count of exchanges sets the detector stop. The rate is per ready question. This observes the cost of the packet and the effect of a nonuniform medium. An independently calibrated clock in motion, a geometric source and an identification of a stable massive species are still open.

## Replay

Each panel retains the initial reserves, four strict repairs per launch, all face answers, all slot totals and both withdrawal histories. The generator runs each full distribution once and checks every terminal credit on a copy. There are 692,060,160 early and 6,488,064 later draws from these repeated settings. Each digest covers the ordered one-byte slot indices. All reports pass by contacts to every home. The OPH Python executable ran from the [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72) on Windows and Linux. Both gave SHA-256 d014faa59d5d5b17fc92b0ec0c6d372f02965425693a6d8da14f5be6dc06a110 on the uncompressed records. Both runs use the same implementation.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_watch.balance.run 6
python -B -m model.candidate_laws.duet.experiments.duet_watch.balance.check
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_watch/balance
~~~

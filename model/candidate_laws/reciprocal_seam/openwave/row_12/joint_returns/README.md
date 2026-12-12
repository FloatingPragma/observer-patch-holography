# Can two individually random readings reveal charge?

On one circuit observers 17 and 14 each get a fair plus or minus sign. **Their signs agree with probability 48.72%.** On the tested reader this singles out a colour charge one third of a weak unit above the upper weak stock. Neither observer needs to know an electric recording to compare the signs. A separate weak calibration against an empty site fixes the absolute zero. These are exact probabilities of a commissioned experiment on Reciprocal Seam. The electric write used to compute them supplies the fraction. [Design and prior knowledge](DESIGN.md) · [Receipts](readings.json) · [Lean implications](JointReturns.lean)

## What the neighbours compare

Each observer keeps the reference half of one five-letter stock and sends the other half around a shared ring. The first sends it around three times and the second once in reverse. A schedule of full exchanges returns both stocks. Each compares the return with its own reference using one of the law's two-outcome tests. On fresh copies they change the number of laps. They pool sign pairs and count agreements. One pair cannot determine the probability.

| Readers | Circuit | Exchanges for the first test |
| --- | --- | ---: |
| 17 and 14 | Complete Level 1 sphere, 17–14–32–70–29–17 | 16 |
| 1557806850 and 1557806145 | Level 202, first ten-owner ring | 36 |
| 1557806862 and 1557806863 | Level 202, second ten-owner ring | 36 |

The [Collider replay](circuit.mjs) uses the released exchange columns and enrollment. It computes 25 alternatives for each of 11 routes on each ring, making 23,850 exchange calls, plus six for calibration. The [joint probabilities](joint_returns.py) use the registered [terminal effects](../../../coupled/ELECTRIC_READERS.md#exact-chart-and-flux-calculation). The two bookings together, their order, initially vacant other ring sites and fresh copies are supplied. The original archive supplies wiring. It contains no such paired terminal experiment. Only appointment order matters. No duration is inferred.

Every link starts at a common sharp reference independent of the letters. Its final change is kept, unread. The stocks retain coherence with their own references. There is no intermediate sharp letter measurement, pulse, free face step or controlled choice of route. Recording which letter the first holder sent destroys the correlation. This matters even when individual signs continue to look fair.

## How the inference works

Write the single charges as $q_i$, with $i=0,1,2,3,4$ in detector order. A complete forward lap deposits $-q_i$ at every oriented edge, relative to the vacancy. Each crossing moves the letter and contributes the opposite of its charge times its direction, also when two letters cross each other. The total after $k,m$ laps is therefore $-kq_i-mq_j$. Every route restores both stock positions. The Collider checks both endpoints of every exchange. On a tree the divergence fixes the edge changes after a return, so this detector needs a cycle.

The two initial stock-reference pairs give 25 equally weighted amplitudes. When tracing the final links, two histories can interfere exactly when their final changes agree. For a diagonal blade $a$, the local sign operator between returned letter-reference pairs has entries $i(a_r-a_s)/5$ with $i$ the imaginary unit. Its mean vanishes by antisymmetry. With blades $a,b$ the product mean $R$ obeys

$$
625R=-\sum_{ijrs}(a_i-a_r)(b_j-b_s)
  [k(q_i-q_r)+m(q_j-q_s)=0].
$$

The bracket is 1 for equality and 0 otherwise. Each sign pair $(x,y)$ has probability $(1+xyR)/4$. These probabilities describe single-run outcomes. No sampled counts enter.

**Check the three equal charges.** On one positive lap each, use the same blade at both ends. For a blade comparing two labels $u,v$, let $D(g)$ be the sum of $a_i-a_r$ over gaps $q_i-q_r=g$. Then $625R=\sum_g D(g)^2$ since $D(-g)=-D(g)$. If $q_u=q_v$, exchanging those indices cancels each sum. Conversely zero implies $\sum_g gD(g)=10(q_u-q_v)=0$. The adjacent comparisons give $625R=0,0,36,44$ in order. Thus the first three charges agree and the two weak charges differ. Giving any single colour the upper charge breaks at least one of the first two equalities. Merging the weak charges removes the last signal. This extension followed the first replay.

**Identify the fraction.** Let $e=q_3-q_4>0$ by convention and $t=(q_2-q_3)/e$. Use blades $a=(0,0,1,-1,0)$ and $b=(0,0,0,1,-1)$. At three forward laps against one reverse, the computed probability law has numerators $(609,641,641,609)$ over 2,500 for $++,+-,-+,--$. Hence $625R=-16$. Only $t=1/3$ gives this value. To exhaust real alternatives, every possible equality in the bracket is affine in $t$. The [decoder](joint_returns.py) tests all 14 isolated roots and the common result off those roots. The nearest rival gives $-24$ at $t=1/2$. An error below $4/625$ in the mean, or $2/625$ in agreement probability, suffices to separate the target from the other ratios given the verified charge classes and ideal sharp-sector model. Broadened link packets require their own overlap calibration. The test does not bound that error.

For the [integer proof](JointReturns.lean) use a common charge denominator. Group the ordered gaps into colour minus upper, colour minus lower and lower minus upper, with their reverses. The sums of blade differences on these three groups are $(4,1,1)$ and $(-3,3,-2)$. A gap matched to its own group cancels at lap ratio three. The six cross terms give the function `numerator`. Lean checks its inversion and margin. The [tests](test_joint_returns.py) compare the grouped calculation to the full sum and separately contract the two positive sign effects for every saved route.

| Signed laps | $625R$ | Probability of agreement |
| --- | ---: | ---: |
| 3, −1 | −16 | 48.72% |
| 4, 1 | 24 | 51.92% |
| 4, 3 | −6 | 49.52% |
| 3, 1 | 16 | 51.28% |
| 6, −2 | −16 | 48.72% |
| One holder stays home | 0 | 50% |

The two four-lap comparisons follow from the inferred ratio on all three rings. Setting $t$ to 0, 1/6, 2/3 or 1 gives 50% agreement on the first test. Reversing the colour sign alone to −1/3 gives 51.28%. Those are changed writes with the same route, weak calibration and colour symmetry.

**Why this length.** On an $n$-site ring the net number of times the two returning letters pass each other is $k-m$, by their relative displacement. The remaining signed travels against vacancies are $nk-(k-m)$ and $nm+(k-m)$. Summing the three absolute values bounds the exchange count from below. Breadth-first search attains that bound on the listed routes. A shorter route than $4(n-1)$ implies $|k|,|m|<4$ since each letter advances at most once per swap. The tests exhaust those shorter returns. At $t=1/3$ and $7/13$ their partitions into equal final link words coincide. Even a joint material measurement cannot distinguish these two values there. This minimum covers only two independent letters each returned home by full swaps on these rings.

## Absolute charge and the limit of the result

Adding half a weak unit per occupied load shifts every cycle recording of the first test by −1 weak unit and leaves all sign probabilities unchanged. More generally, on a fixed sequence of full exchanges and primary services with sharp loads, the load history is identical for every internal alternative. Adding $r$ per load translates each link by $r$ times the net load received there, common to every term. Tracing the links removes that translation. This argument assumes no intervening operation sensitive to the translated links and no coherent alternatives with different load routes.

On separate sharp copies at the same first gate, each initially vacant observer receives an upper or a lower weak stock. The two pulses are 0 and −3 raw units on each ring. With this calibration the inferred colour charge is $+e/3$. A region containing two colours and an upper or lower would read $+2e/3$ or $-e/3$ under additive charge. Two upper groups and one lower give $+e$, and one upper group and two lower give zero. These are conditional implications. Absolute exterior flux also needs a balanced opening, and the two-stock experiment does not establish confinement or the selection of such constituent groups.

**OW-12 is Partial on Reciprocal Seam, expected 🚧.** The sign comparison resolves the charge ratio without an electric input to the decoder. It needs the registered electric shift in the process. Other couplings give valid joint sign laws, so the comparison supplies no independent requirement fixing that shift. The [published criterion and ruling](DESIGN.md) allow the observer route. There is no claim of a localized string.

## Reproduce

Release `20261203-electric-seams-v1`, run manifest SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The receipt binds the Level 1 and Level 202 radius-7,904 manifests, the Collider binary, reader and blade list. From RER, use the sibling Collider checkout or pass `--ldc`. Adding `--archive` with the [observations directory](../../../RUNS.md#local-data-and-collider) rereads the named gates. Ordinary verification leaves the receipt intact. Only `--write` regenerates it.

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_12/joint_returns
python3 -B "$p/joint_returns.py"
python3 -B -m pytest -q "$p"
(cd Lean && lean -DwarningAsError=true "../$p/JointReturns.lean")
~~~

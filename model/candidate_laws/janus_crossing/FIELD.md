# Can a field reader locate a hidden launch?

**Yes, on these two 80-home preparations of Janus Crossing.** A reader given the chart and the bank, and from the records only the later signed directions of every home, chose the correct sending address in 145 of 160 releases. With the forty possible senders excluded from the receiving group it found 120. Replacing each triple by its vector sum lost information that no choice of reader can recover. A different summary with 264 possible values preserves the whole likelihood. The sum has 304 values.

Janus Crossing is an experimental relative of [Janus](../janus/README.md), the reference law. The final law remains open. This comparison uses the signed directions $xq$ and $yq$ from the [Crossing repair](README.md#1--repair-and-memory). The result belongs to Crossing. Here the control of three signs changes the joint distribution. The propagation is an effect of that control. A correct address identifies an intervention on the supplied chart. It gives no physical distance, persistent particle, charge or mass.

[Plan](FIELD_PLAN.md) · [Detector](field.py) · [Location](locate.py) · [Sums](aggregate.py) · [Bounds](capacity.py) · [Receipts](field.json) · [Checks](test_field.py)

## 2a · What the reader gets

Use equal opening products. In the first bank prepare the difference at the 20 central children. In the second change only the mark at home 3. Within each bank launch one paired probe at each address from 0 to 79. Supply the bank, grouping by home, local gateway order and correspondence of the ten **post-launch** words. Each home keeps the pages it wrote. Each neighbour gets the same pages one record later. Pool one copy per author. Keep the seed, raw requests, both report signs, verdicts, unprojected products, opening and launch pages out of the reader.

For a page with signs $x,y$ and requested unit vector $q$, test the first channel's $xq$ and $yq$ **separately**. These are signed directions in the installed port frame. The comparison uses dot products within an author's own stream. Each author may use a different fixed turn. A turn that changes between readings would need calibration.

### A signal that disappears on a single word

Write $R=xyq$ for the retained direction. For fixed draws, reversing a request changes its verdict and leaves $R$ alone. Reversing the pole changes both signs and also leaves $R$ alone. By induction the entire stream of $R$ is unchanged by the controller's turns, including changes of paired launch. The [matched calculation](test_field.py) checks this on both chart sizes. A different request axis breaks the equality in the contact service. The matched draws serve only to check the law.

For the probability calculation take independent ideal Janus draws. With uniform requests the [Janus verdict formula](../janus/MEASUREMENTS.md#the-full-page) gives transition probability $(1+p\cdot r)/12$ from a retained port $p$ to a new one $r$. Both requests on the new axis contribute. Uniform input is stationary. The independent first-channel request orientations make the entire $xq$ stream uniform and independent of the imposed products. Its separate use is a control.

For the other command $z=yq=xR$, condition on the product $s_t=\pm1$ of the three first signs of word $t$. The sign triple is uniform on the four choices with this product, independently of the retained directions. The [controller calculation](README.md#how-much-of-the-joint-reading-does-the-controller-supply) gives this independence even after the contact feedback, since the products are fixed by the preparation. The two channels have independent retained streams. Orienting a second request relative to the first preserves its axis and reset.

For successive triples with directions numbered 1 to 6 put

$$
 K_t=(z_1\cdot z_2)(z_3\cdot z_4)(z_5\cdot z_6),\qquad \sigma_t=s_t s_{t+1}.
$$

Relative to independent uniform directions the **entire ordered record** of one home has density

$$
 L=\prod_t(1+\sigma_t K_t).
$$

To see this, expand the product of the page transitions $1+x_i x_{i+1} z_i\cdot z_{i+1}$. On averaging the signs, a word survives only when all three of its sign exponents have the same parity. The odd words occur in even number. Each adjacent pair of odd words has the three edges 12, 34, 56. Adding such pairs modulo two produces every even set of words uniquely because the words form a path. Successive edge triples are disjoint, including across overlapping pairs of words. The path of pages has no cycles, so the chosen edges are unique. This gives the formula.

An isolated triple is uniform for either sign. Successive triples carry the change. Under independent uniform directions the signs and magnitudes of consecutive dot products are independent across edges. For any previous port the next gives each of $+1,-1$ once and each of $\pm1/\sqrt5$ five times. The likelihood factors on disjoint edges, so the $K_t$ remain independent given the signal. Their signs have correlation

$$
 \gamma=\left(\frac{1+\sqrt5}{6}\right)^3 \simeq 0.15689
$$

with the true changes. Multiplying the two channels' sign readings predicts changes of the difference bit with correlation $\gamma^2$. This weak reading of the counter shares its signal source. There is no independent proper-time calibration.

### What summing loses

For a triple $z=(a,b,c)$ define its left and right vectors

$$
 u(z)=(b\cdot c)a,\qquad v(z)=(a\cdot b)c.
$$

Then $K_t=v(z_t)\cdot u(z_{t+1})$. Each end has 24 possibilities. Among the 1,728 triples just **264 pairs** occur. Code the pair by its index. [Exhaustion](test_field.py) checks all $12^6$ adjacent triples against the direct dot products. The location test runs through this code.

This is minimal for replacing each word separately while preserving every local likelihood ratio for the two adjacent changes in every ordered context. A neighbouring triple with all three directions identical tests either end against any port. Different ends differ on some such dot product because the ports span three dimensions. Varying the corresponding change sign distinguishes the likelihoods, including a zero probability if the dot product is a unit. The other neighbour can be chosen off both relevant axes. Even in the free equal-opening sector, the first two change bits span both binary coordinates at every home as the launch varies. The test checks the rank on unit launches. The bound concerns this context requirement. A smaller encoding might suffice for a fixed decision or a particular bank.

For the sum $b_*=a+b+c$, let $g(b_*)$ be the average of $v$ over uniform triples with that sum. Reversing the order gives the same average for $u$. Exact sums have 304 values. The six signed counts on unoriented axes encode exactly the sum. Dotting the sum into each axis recovers its count as the rational coefficient in $m+n/\sqrt5$. With rounded directions this identification would need a separate check.

For two sums the factor is $1+\sigma_t g(b_t)\cdot g(b_{t+1})$. Enumeration gives mean absolute contrast $(353280+1347840/\sqrt5)/(5\cdot12^6)$, about 0.06404. Overlapping comparisons need the joint distribution of both ends of a word. The [full sum reader](aggregate.py) starts with the conditional frequencies of the right end given the first sum. For each later sum multiply every earlier right weight by $1+\sigma_t v\cdot u'$ and distribute to $v'$ using the uniform triple frequencies of $(u',v')$ at that sum. Sum the final weights and multiply across homes. These are positive sums of nonnegative terms. Zero factors are exact. A nonzero edge factor is at least $1-1/\sqrt5$. For ten words, even one contributing path per home has conditional frequency at least $33^{-10}$ before the edge factors. The program combines paths within each home before adding log likelihoods across homes. It treats log likelihood gaps up to $10^{-8}$ as unresolved. No such decision occurred. Direct enumeration checks short records.

## 2b · Who sent the probe?

The [launch equation](README.md#2a--what-the-first-channel-predicts) gives a template of nine change signs for each address at every receiver. Compare the same set of candidates for every trial in a bank. The ordered reader maximizes the full likelihood, comparing integer coefficients of $1$ and $\sqrt5$ after common factors cancel. Report a success only for a unique correct address. The two votes use five disjoint pairs, with equal weight. The parity split supplies the parity of the launch, then uses only readings from the opposite forty addresses. The full sum reader, compression and accuracy bounds were developed after the planned tests.

| Reader | Central marks | Change at 3 | First-sign control, both banks |
| --- | ---: | ---: | ---: |
| Ordered likelihood | 75/80 | 70/80 | 1/160 |
| Ordered likelihood, separate receivers | 61/80 | 59/80 | 1/160 |
| Ordered vote | 38/80 | 30/80 | 1/160 |
| Sum vote | 5/80 | 4/80 | 1/160 |
| Full sum likelihood | 29/80 | 19/80 | Not run |

The ordered vote tied 26 times, the sum vote 41 times. Neither likelihood reader tied on the second signs. On the first signs the ordered likelihood sometimes gave every address zero probability, as the [complete counts](field.json) show. The ordered change model is inappropriate for that control.

### Does changing the preparation reach other homes?

For each sender omit its own book. Keep the 34 homes with equal predicted difference histories in the two banks, subject to that omission. Among disjoint word pairs keep those for which the second bank predicts the opposite change from both the first bank and the frozen comparison in the second. The selection used only the equations. There are 738 such comparisons per bank.

Multiply each detector sign by its bank's predicted change. On these pairs the ordered totals were 80 and 150. The corresponding first-sign controls were −42 and −2. Combining the two banks gives a contrast of 0.15583 against 0.15689 predicted. In the second bank the frozen comparison gives the opposite score. The sum votes gave totals 38 and 20, too weak to settle this comparison at the stated precision.

| Mean signed score | Pairs per bank | Prediction | Central marks | Change at 3 |
| --- | ---: | ---: | ---: | ---: |
| Ordered | 32,000 | 0.15689 | 0.16313 | 0.15769 |
| Ordered control | 32,000 | 0 | −0.00881 | 0.00300 |
| Sum | 32,000 | 0.06404 | 0.05694 | 0.06406 |
| Sum control | 32,000 | 0 | −0.00194 | −0.00738 |
| Counter changes | 57,600 | 0.02461 | 0.02451 | 0.02826 |

The scores lie in $[-1,1]$. For disjoint pairs, every function invariant under reversing an entire pair has the same joint distribution as under the separate pair densities. In the likelihood expansion an edge between pairs changes sign under reversal of an incident pair. Any nonempty subset of such edges has an endpoint, so it averages to zero. This applies to both votes. The counter comparison uses all nine independent edge triples. Under independent draws a simultaneous 95% Hoeffding radius for up to 24 means is $\sqrt{2\log(960)/N}$, below 0.021 for 32,000, 0.016 for 57,600 and 0.097 for the 1,476 combined comparisons. The recorded tapes have exact scores. These sampling bounds describe the ideal preparation.

The [accuracy bounds](INFORMATION.md) separate the two instruments for **any** decoder of these sums. They do not compare a different field, an extra preparation or a longer history. The tests locate a signal from ordered records on a surface. The two-channel controller remains a complete classical explanation.

### Do two groups agree and predict a third?

This [follow-up](FIELD_PLAN.md#2b--independent-groups-and-later-prediction) reuses the 160 releases. Give the readers the bank and the block of twenty consecutive addresses containing the sender. Omit that block. For example, when it is 0 through 19, the first two groups contain 20 through 39 and 60 through 79. Reserve 40 through 59 as the third group. Rotate the assignment for the other blocks. Membership, alignment and the ability to pool records are supplied.

The [two groups](panels.py) use words 1 through 7 independently, then pool them. Each decision compares the same twenty senders. Count a tie or no compatible sender as unresolved. Only the pooled decision predicts the opposite group's changes from word 8 to 9 and from 9 to 10. Abstentions contribute zero.

| Bank | First right | Second right | Same unique choice | Both right | Pooled right | Pooled unresolved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Central marks | 25 | 17 | 7 | 4 | 38 | 0 |
| Change at 3 | 18 | 21 | 7 | 5 | 34 | 2 |

Agreement was rare. Five of the fourteen agreed decisions were wrong. Together the groups found 72 senders out of 160, compared with five on the first-sign control. These data fail a requirement of reliable independent identification.

Multiply each later ordered detector sign by its forecast and sum. The two totals were 280 over 3,200 predictions and 276 over 3,120. The frozen comparison agreed on all the first bank's forecasts. In the second it disagreed on 702, where the Crossing score was only 20 over 702. This weaker comparison leaves a frozen explanation open at the detector's precision.

To test whether the forecasts carried information about the particular release, exchange the third group's readings within the prescribed address pairs. With second signs the actual matching won 47 times, lost 20 and tied 13. With first signs it won 31, lost 26 and tied 23. Conditional on the non-ties, if the held-out records were independently exchangeable within pairs given the forecasts, the one-sided probability of at least 47 wins would be about 0.000654. The same calculation gives 0.2983 for the control. This comparison treats each pair as a unit. The two later signs share their forecast, and the trials already served the location experiment above. This is evidence for an association across groups on these records. It does not show that the same object persisted or that an early group delivered its prediction to a later group before settlement.

## Replay

The [receipts](field.json) give starting seeds, counts and SHA-256 digests in [the same order and encoding](README.md#replay) as the other Crossing runs. The [Collider driver](collider.mjs) checks the new 160 streams together with the original 442. It uses the same pinned kernel. The matched reset calculation and the bounds are separate from those settlements.

~~~sh
python -B -m model.candidate_laws.janus_crossing.locate
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_crossing/test_field.py
node model/candidate_laws/janus_crossing/collider.mjs "$LDC/docs/kernel"
~~~

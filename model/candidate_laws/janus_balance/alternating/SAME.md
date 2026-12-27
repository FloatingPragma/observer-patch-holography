# Can one response table serve all three gateways?

**A single common response misses the difference.** At the same home with the same incoming packet and requested port the measured contrast was .253 against a prediction of .209. The control gave .018 against zero.

[Plan](SAME_PLAN.md) · [Reader](same.py) · [Counts](same.json) · [Tests](test_driven.py) · [Source experiment](DRIVEN.md)

The [next test](FRAMES.md) gives the senders and receivers independent frames on new releases.

Follow-up on the same 20-home releases of driven alternating Janus Balance. Janus is the reference candidate and the final law is unknown. The source experiment had already scored emission 2. This audit scores different answers on emission 1. It is not an independent replication.

## 1 · Substrate

Each home looks in its own first direct deliveries for two identical incoming packets. This includes the same starting port, orientation, count, destination, question, pulses and product. The packets are parts of different words. The remaining reports in those words can distinguish them. Require opposite signs of the [reciprocal comparison](DRIVEN.md) on their incoming contacts.

## 2a · Observer measurements

Follow both continuations at this home. Require two sharp requests with the very same port. Use the first qualifying pair in native order. Neither of the two new products is used to choose the pair. Every step uses delivered reports and the locally issued words. The next recipients agree on the copies.

Both preparations therefore give the same unturned prediction $a$ and the same turned prediction $b$. Call the products on the positive and negative contacts $w_+,w_-$. Read

$$
S=\tfrac12\operatorname{sign}(a-b)(w_+-w_-).
$$

For the turn rule the conditional expectation is $|a-b|/2$. For the control it is zero. More generally, any response table giving equal conditional means at the same home to the same packet and question gives zero, however that common table depends on the earlier readings or the set of requests.

## 2b · Comparisons across homes

Condition on all opening reports and the current request ports. This fixes the pairs. The product draws use independent tickets across homes on that conditioning. The same concentration test applies to a rival with conditionally independent pairs across homes, or with zero conditional mean difference even given earlier pairs in the sample. Within each pair no independence is needed for the common-mean test. With at most one pair per home, $|S|\le 1$ gives simultaneous 95 percent radii $\sqrt{2\log(80)/N}$ for the two means.

| Service | Equal pairs | Predicted | Measured | Simultaneous 95 percent interval, rounded out |
| --- | ---: | ---: | ---: | ---: |
| Turn | 756 | .20932 | .25265 | [.14497, .36032] |
| Control | 800 | 0 | .01750 | [−.08717, .12217] |

The intervals separate and only the control includes zero. The [counts](same.json) store the opening product, common requested port, two new products in comparison order and count. The book digests match the [previous experiment](driven.json). Its test replays both readers together.

This excludes one common conditional mean under the stated assumptions on pairs. Allowing a different response by contact restores the exact [detector alternative](DRIVEN.md#what-the-result-leaves-tied). Two equal incoming packets need not have identical surrounding records. The test detects the consequence of that distinction without identifying a unique physical cause.

~~~sh
python -B -m model.candidate_laws.janus_balance.alternating.same
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/alternating/test_driven.py
~~~

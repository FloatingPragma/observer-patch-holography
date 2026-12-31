# Can one observer predict the clock reading at the other end?

**Yes, in events known to the two readers.** On the fresh whole spheres, the sender predicted 1,528 remote arrival readings exactly from its own book and first place in the receiver's priority. In 1,223 exchanges it could also separate the outward trip, activity at the other end and the return. In another 42 exchanges, information sent the long way reached the responder before the direct reply. The split needs a correction there.

These are readings of [level-indexed repair v0.1](../../../SPEC.md). This clock counts newly known receipts. It can stand still while a payment travels. It gives no calibration of proper time. The [change of partner](NEARBY.md) tests whether the same clock works for other readers. The final law remains open.

[Reader](pair_time.py) · [Native experiment](pair_acquire.py) · [Books and routes](pair_time.json.gz) · [Check](same_clock.py) · [Tests](../../../test_pair_time.py)

## 2a · Which clock?

By A's \(i\)th receipt, let \(j\) be the latest credit of B that A has learned. Read \(T_A=i+j\). Read \(T_B\) by exchanging the names. These are precisely the two prefixes of receipts of the pair in each event's causal past, including the event itself. Each payment passes on both maxima and a receiver advances its own count. No receipt is counted twice. An issue uses the current reading. These choices give equal weight to receipts of the two readers. The rule supplies the marks. The choice of weight is ours.

A payment from one reader to the other strictly increases the reading from issue to receipt. The recipient learns at least the sender's current credit and records one receipt beyond every credit the sender can know of the recipient. This gives a common order for the paired events even when the [raw clocks admit no constant conversion](RATES.md). There is no separate signal recording a physical second.

## 2b · Predict a receipt before reading the other book

A receives a direct payment from B. In the first dispatch after that intake, A pays B. At that issue write \(i\) for A's credit and \(j_0\) for the reported B credit. The [reader](pair_time.py) makes its prediction as soon as the issue is present, even if a reply never comes. The rank \(s\) of A among B's possible payers starts at zero.

* B carried its latest credit on the preceding payment. No newer B credit can reach A in the same intake. That intake funds the dispatch in question.
* By the alternating service rule A's request reaches B in its very next receiving opportunity. At most \(s\) other payers can precede A there. B learns A credit \(i\) exactly on this direct contact.
* Thus B's receipt credit \(r\) lies between \(j_0+1\) and \(j_0+1+s\). The clock reads \(i+r\). At first priority this is the single value \(i+j_0+1\).

The service rule predicts which marks arrive. Neither reader dates an event by a service index.

### What changes before the answer?

Take the next payment from B. Set aside cases where A has paid B again. Let \(l\) be A's receipt credit at return, \(j\) the B credit delivered on it, and \(i'\) the latest A credit known at B when B issues the answer. The four readings in order are

\[
 i+j_0,\qquad i+r,\qquad i'+j,\qquad l+j.
\]

Their differences are \(r-j_0\), \((j-r)+(i'-i)\) and \(l-i'\). The middle term counts activity learned at B after acceptance and through issue. A large value can include other payments in the very same intake. It does not by itself establish delayed service. Likewise the two travel terms include activity before local registration.

A can list every possible \(i'\) from its own book. Include \(i\) and the A credit on every subsequent issue before the answer returns. If the list has only one distinct credit, A predicts B's issue reading exactly. This is a reconstruction on receipt of the reply, separate from the earlier prediction at launch. With first priority it determines all three differences. B's own journal independently gives both intermediate readings.

The list lies in \(\{i,i+1,i+2\}\). After paying B, A can issue at most twice before the same door comes round. If a later dispatch carries a newer mark, it must pay at least as many units as arrived in its funding intake, since there are at most three arrivals and a resident unit remains. A previously funded dispatch without a new intake carries no newer credit. Applying this bound through the last issue before the reply proves the claim. The list is an upper bound on the alternatives. No assertion that every entry can occur is needed.

## Can the sender tell whether B answered at once?

**Even four exact readings can hide a second dispatch.** On Level 202 take the [paired preparation](EXCHANGE.md) with seed 86068 at ordinary priority, A at 123592 and B at 123599. Advance the starting door at 123637 by two. Compare with the same preparation after advancing the door at 123609 by one as well. The [native replay](dispatch.py) settles both interiors of radii 118 and 120, reversing work order on the larger one. This is a counterexample found by search.

In both openings A sends payment 35 to B at credit 100. B registers it at 115 and sends payment 40 back at 117. A receives it at 101. The four pair readings are 214, 215, 217 and 218. A predicts both intermediate values. The opening and all 204 further entries at A through the reply agree field for field, including the marks. Now ask B what happened between accepting the request and issuing the answer, inclusive. Write C for a credit and D for a debit.

| Starting doors changed | B's entries | Dispatch containing the answer | Next entry at A |
| --- | --- | --- | --- |
| 123637 alone | CCDDCD | Second | Credit |
| Both | CCCDDD | First | Debit |

In either case two other issues precede the answer. In the first case a new intake intervenes. There must be a second dispatch. In the other case the three consecutive issues form one dispatch. After the intake a dispatch with fewer than three issues spends all spare stock, so it cannot resume without a receipt. Both cases begin with the request in first place.

Any rule restricted to A's book through the reply must give the same answer on both preparations. One bit from B suffices to tell them apart. Did a receipt follow an issue before the answer? The next local entry at A also separates this pair. The example does not exclude a later decision. It shows that the two units of activity at B do not determine the number of dispatches, even with no indirect update. Neither choice assigns a duration to a dispatch.

The [records](dispatch.json.gz) hold both readers' local words and marks, a digest of the common journal prefix and each settlement fingerprint. Run `python -IB dispatch.py` to reproduce them and compare the expanded entries directly.

## 1 · How the long way beats the reply

If \(i'>i\), a newer report reached B even though A made no further direct payment to B before the answer returned. Follow the [matched tickets](pair_acquire.py) backwards from B's answer. At each register take the last receipt on each incoming side before the selected issue. Earlier payments on that side are already in the corresponding sender's prefix. Search until an issue from A with the newer credit is found. The search uses payment identities, local order and labels. It does not propagate the two clock marks.

On the fresh Level 2 sphere at ordinary priority, register 0 pays 7 for the 824th time. The four readings are 4940, 4941, 4945 and 4946. Ignoring the indirect update would give 4943 for the third. The request took A credit 2467 to B. Before B paid back, A credit 2469 arrived along

\[
 0\longrightarrow33\longrightarrow38\longrightarrow37\longrightarrow2\longrightarrow7 .
\]

The successive ticket numbers on those contacts are 824, 843, 868, 874 and 854. These establish a chain of reports. They do not identify a material unit moving along it.

**An opportunity with no issue is forced.** In every recorded bypass the exhibited path has five payments. The newer issue at A starts at least one A dispatch opportunity after the direct request. Each onward transfer requires a later service of the opposite lane. Thus B can use the new report in its fourth sending opportunity after the request at the earliest. Yet the reply comes in at most three nonempty dispatches. Each must issue at least once and the cyclic hand reaches the required door within three issues. Any dispatch that misses the door is short and a receipt must precede the next one. B can count these dispatches from the runs of issues in its book. So at least one opportunity was silent. The inference concerns the repair protocol. It supplies no duration for that silence.

## Results and limits

The pair is 0 and 11 on Level 0 and 0 and 7 on Levels 1 and 2. Use both directions, the default placement, four initial units and both priorities. Reversing independent work reproduces each settlement. The prediction rules were set before the second seed. All ranges included the true reading. Forcing first priority where the rank was positive missed 1,371 arrivals on the fresh seed.

| Comparison | Development seed 1477 | Fresh seed 74831 |
| --- | ---: | ---: |
| Requests, including any without a reply | 3,030 | 3,056 |
| Exact arrival predictions at first priority | 1,515 | 1,528 |
| No reply by settlement | 0 | 2 |
| Further request before return | 200 | 234 |
| Single exchanges | 2,830 | 2,820 |
| Unique issue prediction from the list | 2,458 | 2,446 |
| Both intermediate readings fixed | 1,229 | 1,223 |
| Newer report found on another route | 44 | 42 |
| Of those, advances of two credits | 10 | 32 |

On the 36 existing [Level 202 windows](RATES.md), all 1,521 predictions with first priority agreed. Of those, 1,188 fixed both intermediate readings. The other priority gave 765 ranges, with 729 misses if treated as first. There are 18 requests with no return in the retained windows. Their eventual outcome is outside this count. These observations reuse preparations and often the same physical contacts. They are counts of checks, with no sampling interpretation.

Run `python -IBS pair_time.py` for the windows, `python -IBS same_clock.py` for the saved whole-sphere comparisons and `python -IB pair_acquire.py` for fresh native settlements with NumPy and a C11 compiler. The [tests](../../../test_pair_time.py) pin the uncompressed archives. The native replay checks every path against the intermediate journals. The saved summaries alone contain only the endpoints and the selected ticket chains.

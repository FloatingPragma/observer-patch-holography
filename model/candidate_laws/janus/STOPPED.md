# Can choosing when to answer evade the Bell bound?

**On ordinary Janus v1, no, if each setting stays private in the other reader's complete book at its answer.** This includes deciding when to answer from the pages already received. The result holds for any finite list of settings and outcomes, with arbitrary memory and calculations on the pages.

The [Janus Balance comparison](../janus_balance/alternating/FORK.md) explicitly carries the request to the other home. That experiment tests a communicating repair. The following control uses only ordinary Janus records.

The privacy condition matters. On 512 fresh settlements one extra entry on just one setting gives the maximum score of four. It also lets a reader recover the other setting. The two printed answers conceal this failure. At the earlier cutoff the score is two.

This is an exclusion for OPH-05 on the stated interface. Janus v1 is the reference law and the final law remains open. The proof concerns the [ideal independent inputs](SPEC.md#preparation). The [trial](STOP_PLAN.md) checks the timing and the control on actual delivered pages.

## 2a · What the theorem needs

Name two readers A and B. Use a fixed common preparation law. Each sees a fixed sequence of growing sets of records. Contents are random. For a common maximum depth one can repeat the last set as many times as needed. Each reader may stop at any entry based on everything so far. Its **stopped book** includes its entire prefix at that point and the stopping index. Its setting and answer are functions of this book. Include private coins as additional local records. Count every trial, including any refusal. Work on finite alphabets and finite horizons throughout.

Require two properties.

1. **Shared pages suffice at fixed depths.** For any fixed depths $t,j$, knowing A's prefix at $t$ changes the distribution of B's prefix at $j$ only through the entries common to the two prefixes. In particular two positive-probability A prefixes agreeing there give identical conditional laws of B's prefix. This is a property of the full preparation, including any prior selection.
2. **Private settings at the actual stops.** On every B stopped book of positive probability the distribution of A's setting $X$ is its specified distribution. Likewise B's setting $Y$ given A's stopped book. These are conditions on complete local information. Checking the frequencies of the two answers alone is weaker.

Then on all setting pairs of positive probability the answer distribution has the form

$$
P(a,b\mid x,y)=\sum_i w_i\,P_i(a\mid x)\,Q_i(b\mid y)
$$

with the same weights for every pair. In particular binary signs obey the CHSH bound of two. This tests what an observer can infer about the opposite choice. It does not presume access to the seed or a distribution of settings conditional on every hidden variable.

### Why the first property holds here

At a fixed collection each home has the seals in its contact ball. Expand them into complete pages, including every carried prefix. For each author they give the first zero to three replies. The number depends only on the address chart and the collection label. With the chart the expanded list and the book determine one another, including repeated pages.

Each author uses its own opening, questions and poles. The [visitor](network.py) makes a decision from that author's signs. Passive copies never feed back into other authors' answers. The three replies can be dependent within an author. Different authors' lists are independent under the stated draws. For any one author the two readers see nested prefixes, so the shorter is exactly their shared information about that author. Conditioning separately on each author's prefix proves property 1. This covers any fixed patches pooling such books along fixed growing schedules. A seed known to the reader, extra consultations during repair or conditioning on a successful later match changes the calculation.

The same argument extends to a public acyclic network with independent draws conditional on the listed parents, when both readers' fixed cuts contain every ancestor of every entry in the cut. In the union of two such cuts the probability factors into the shared ancestors and one conditional product for each side. No exclusive entry has a parent exclusive to the other side. Hidden correlated inputs, unreported parents or changing the set of records read according to a setting require a new check.

## Why adaptive stopping still works

Use the joint probability matrix of the two stopped books, deleting null rows and columns. For each A book $\alpha$ write $r_\alpha$ for its conditional distribution of B books. Visit A books in decreasing order of depth, breaking ties arbitrarily.

For the current book $\alpha$ at depth $t$, choose a deepest B book $\beta$ of positive conditional probability. Call its depth $j$.

* If no earlier A row charges $\beta$, retain $r_\alpha$. The new nonzero column proves independence from all earlier rows.
* Otherwise take an earlier A book that charges $\beta$ and truncate it at $t$. This prefix agrees with $\alpha$ on everything common with B at $j$, because both are compatible with $\beta$. By property 1 it gives the same distribution for B through depth $j$. Whether B continues past $j$ is already decided by then. The probability of continuing is zero under $\alpha$ and therefore also under the truncated prefix. Thus even the **full stopped** B distributions coincide.
* If the earlier book had depth $t$, this gives a duplicate. Otherwise its truncated prefix has already chosen to continue. Every terminal descendant has depth greater than $t$ and was visited earlier. Averaging the descendant rows with their conditional probabilities gives $r_\alpha$.

Consequently every row is a convex combination of linearly independent retained probability rows $R_i$. Write the joint law as $\sum_i w_i L_i(\alpha)R_i(\beta)$ by collecting each coefficient times its A book probability and normalizing the resulting columns. Discard zero weights. Each $R_i$ has the required $Y$ distribution by property 2 on its original A book. For any $x$, property 2 on B gives

$$
\sum_i w_i\big[L_i(X=x)-P(X=x)\big]R_i=0.
$$

Independence of the rows forces every bracket to vanish. Thus even in each component the settings have the specified distributions and the two books factor. Conditioning on the settings proves the claim. The [finite check](test_stopped.py) verifies the row construction on all 4,056 pairs of stopping trees and relative orders for three independent biased bits.

**A quantitative test.** Keep $X$ exactly fair given B. Allow the conditional bias $|P(Y=0\mid\alpha)-P(Y=1\mid\alpha)|$ to reach $\epsilon$. Every retained row inherits that bound. The least probable setting pair in each component has probability at least $(1-\epsilon)/4$. Every deterministic local table loses at least one of the four parity comparisons. Thus four times the mean signed win, counting a loss as minus one, is at most $2+2\epsilon$. For uniform pairs this is CHSH. Exchange A and B if the other setting is exactly fair. With errors on both sides, linear independence alone gives no uniform control of inversion error.

## 2a and 2b · The one-entry control

Use the first page of each of three authors. Read bit 1 for a positive second sign $y$. Call A's bit $X$, home 1's bit $U$ and B's bit $V$. At their initial seals A chooses setting $X$ and B chooses $Y=U\mathbin{\mathrm{xor}}V$ and answers $U$. These choices are readings from the preparation. They are not independent laboratory interventions.

| Homes | A | B | First collections of $X,U,V$ at A | At B |
| --- | --- | --- | --- | --- |
| 20 | 19 | 0 | 0, 3, 4 | 4, 0, 0 |
| 80 | 79 | 3 | 0, 9, 10 | 10, 0, 0 |

A first page appears in the author's own seal and in all three neighbours' seals. Hence its first collection is the contact distance to the author minus one, floored at zero. Both replays check copies as well as direct deliveries. A collection number counts local entries. The table sets no elapsed duration.

Under the ideal inputs the three bits are independent and fair. Reversing the pole on a first page preserves its probability and reverses both signs. The verdict and every later page are unchanged. Thus an absent first page leaves its bit fair even given all the reader's other pages.

* **Early.** A answers $U$ as soon as it arrives, on either setting. B lacks $X$. A lacks $V$ and hence cannot predict $Y$. The two answers match, giving signed products $(1,1,1,1)$ at settings $00,01,10,11$. The CHSH score is $1+1+1-1=2$.
* **Wait.** At setting zero keep the early answer. At setting one wait one more entry and answer $V$. The exclusive or of the answers is $XY$ in every trial. The score is four. The answers are individually fair conditional on either pair of settings under the ideal draws. Yet A knows $Y$ whenever it waits. Reporting only the selected bit erases that evidence. The two possible selections $\{U\}$ and $\{V\}$ are incomparable. The real later book contains both.

**The delay cost is sharp on this preparation.** Keep B at the seal and use these same settings. Allow any A answer rule and local stopping time. Hold fixed all inputs except the two independent pole reversals controlling $X,V$, so all four setting pairs are equally likely. Until the first copy of $V$ arrives, A cannot tell the two $Y$ choices apart. B cannot tell the $X$ choices apart. Unless at least one A setting waits for $V$, that common input contributes at most two to the score. Otherwise the bound is four. Since whether A reaches the disclosure can depend on $X$ but cannot yet depend on $V$, the fraction with either setting waiting is at most twice the observed wait probability $p$. Thus the score is at most $\min(4,2+4p)$. The two rules attain the ends. Independent mixtures attain the segment for $0\le p\le1/2$. This uses the ideal distribution. It gives no universal duration or delay bound for other preparations.

## Replay

The [bookings](STOP_PLAN.md) use the ordinary law without overrides. The [Collider](stopped.mjs) and [Python](stopped.py) agree on the complete run digests and on the readings. In order $4X+2U+V=0,\ldots,7$ the 256 trials at each size give

| Homes | Triple counts | Waits on setting one |
| --- | --- | --- |
| 20 | 32, 33, 38, 35, 37, 27, 27, 27 | 118 |
| 80 | 35, 32, 25, 36, 32, 30, 32, 34 | 128 |

Every setting was present and every parity prediction held, with no discarded trials. The [receipt](stopped.json) hashes the concatenation of the run digests as raw bytes in increasing seed order. The second hash uses four bytes per trial, $X,U,V$ and A's collection in the waiting rule. Use the [pinned kernel](pinned.mjs).

~~~sh
python -B -m model.candidate_laws.janus.stopped
node model/candidate_laws/janus/stopped.mjs /path/to/large-defect-collider/docs/kernel
python -B -m pytest -q model/candidate_laws/janus/test_stopped.py
~~~

For a proposed repair, check first whether the cut at which a question changes the records is still a fixed prefix with sufficient shared pages. If so, changing the sign weights, adding private memory or waiting longer cannot by itself defeat the theorem. A setting that chooses a different contact or a hidden correlation across the cuts needs its own independence, timing and no-signalling tests. The one-entry control shows why matching a score alone cannot settle that question.

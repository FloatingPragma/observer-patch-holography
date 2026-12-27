# What does it cost to keep the tag?

**Janus Scatter · alternating turn · 1 and 2a.** On an 80-home settlement one isolated sign requires eleven constraints of one bit each on fresh words. It uses no extra page. The cost is a log likelihood relative to a specified service. It has no conversion here to work, elapsed time or mass.

[Preparation and detector](README.md) · [Local operation](../law.py) · [Checks](test_alternating.py)

## What is reversible?

At a home let $u_k$ be zero for an empty contact and the tag $\pm1$ of a negative contact otherwise. Choose $s$ equal to the sole tag if there is exactly one occupied contact, and $-1$ otherwise. The new triple is
$$
v_{k+s}=-u_k .
$$
The occupied count is preserved. For one output the entering tag is the negative of the departing tag, which fixes the shift. Otherwise the shift is fixed. Rotate back and negate to recover the input. Crossing contacts is also invertible. This statement concerns the ternary data only. It does not reverse a directional measurement.

With independent identical preparations giving the two tags equal weight conditional on occupation, an array has probability depending only on the occupied count. All such product distributions are therefore stationary for this operation. This holds for the ideal ordinary opening. Indeed a uniform request times an independent fair verdict gives a signed direction independent of that verdict. At a negative opening its first pulse sign is minus the verdict. The trajectory tests use specially chosen openings.

## How to encode it

Use pairs $i=0,1,2$ of pages as in [Routed](../repair/README.md). If the route is $\delta$, pair $i$ has its second page on contact $k=i-\delta$ modulo three. Let $a_i,b_i$ be the two pages' second pulse signs and put $c_k=-1$ when $v_k$ is nonzero, $+1$ otherwise. Use
$$
a_i=v_k\text{ on occupied outputs},\qquad
b_i=c_k a_{i+1}a_{i+2}.
$$
Every remaining $a_i$ is freshly fair. An addressee sees the complete word, so it can recover $c_k$ and, for $c_k=-1$, the tag $a_i$. A request and its verdict do not by themselves reveal this tag.

Changing a mask reverses the chosen probe if necessary. Both of its pulse signs reverse together. Their product, the verdict, is unchanged at given input, probe axis and request. The [stopped counter](../repair/PROJECTION.md#why-the-service-realizes-the-constraint) therefore still gives the same local directional kernel. Routes may change on later entries. The old sign path and its forecasts do not carry over.

At a site with at most one occupied output, the triple of second-page signs remains uniform on the four choices with product $\prod_k c_k$. The map from the three first masks to the three pairwise products has the two preimages $a,-a$ for each reachable result. Fixing one mask removes one preimage uniformly. With two or three occupied outputs, only two or one second-page triples remain conditional on incoming tags and route. Thus the original vote distribution is not an assumption at collisions.

## Full record comparison

Define $Q$ by keeping this same tagged input **reader**, turn and choice of questions and probes but refreshing all three first masks independently and fairly. On the next entry the reader takes the tags that actually arrived. Let $L$ be the alternating service. Conditional on the opening count $m$ and the same opening law, the full ledger of $L$ is the law of $Q$ conditioned on keeping every required mask. Indeed at each entry with $k$ occupied outputs at a site, the chance of keeping all the required signs there is $2^{-k}$ given all earlier inputs. At each active entry the sum of those counts is $m$, also under $Q$. For $T$ comparisons per home the chance of satisfying every constraint is $2^{-mT}$. On that event the likelihood ratio is constant. Hence
$$
D(L\Vert Q)=mT\ln 2,\qquad
D(P\Vert Q)=D(P\Vert L)+mT\ln 2
$$
for any alternative $P$ supported there and absolutely continuous with respect to $Q$. The cost comes from keeping a correlation even though the number of communicated bits has not changed. The alphabet and the required tag transport are choices.

There is also a full-book version with fair verdicts as reference. Keep $Q$'s service for the signs and replace verdicts by independent fair coins to get $R$. On the allowed records
$$
\ln\frac{L}{R}
=mT\ln2+\sum_{\text{pages after opening}}\ln(1+w\,p\cdot q).
$$
Here $p$ is the signed direction used, $q$ the request and $w$ the verdict. Under the [pooled comparison constraints](../repair/PROJECTION.md#the-feasible-class) with equal site weights, the mean counts of the three allowed log terms are fixed. As there, taking expectations gives the same divergence identity with $R$ replacing $Q$ and $D(L\Vert R)$ replacing the constant cost. This proves a minimum for the full book conditional on those constraints. It does not assert that the local-block version for Routed survives changes in the joint distribution of votes and tags.

A tag that is freshly randomized after each turn has the same local alphabet. In the isolated sector, after observing the first turn it matches eleven prescribed turns with probability $2^{-10}$ including that first turn. This comparison assumes independent draws and observation of all eleven turns on the complete contact chart. It is not a probability for a partially observed group. The result gives no physical clock or particle identification. The final law remains open.

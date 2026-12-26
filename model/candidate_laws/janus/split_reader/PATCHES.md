# Can readers recover the signal after dropping the names?

**Janus v1, 80 homes.** Two disjoint groups recovered every author's first verdict on each of sixteen ordinary runs. Each listener disclosed ten counts. Either group could lose any two listeners or correct one changed report. On some nearby groups a six-source ambiguity survives all their counts. One extra bit resolves it.

These are results about copying and comparing records. Reversing a single opening changes no other author's own verdicts. The final law remains open.

[Plan](PATCH_PLAN.md) · [Count reader](patches.py) · [Checks](test_patches.py) · [Native runs](books.mjs) · [Replay](patch_replay.py)

## 2a · What the detector records

Calibrate once with [home 0's final book](README.md) at seed 2012. The same addresses and contact assignment apply across runs. At collection $r$, starting from the listener's own seal at zero, count the new author seals that begin with a negative verdict. Ignore earlier copies in the incoming prefixes. The detector inspects author seals locally. The decoder receives only the counts and the identity of the listener. It receives no list of individual contributors, questions, private tape or release index.

Write $m_j=1$ for a negative first verdict at $j$, zero otherwise. The fresh counts are $D_r m$, where $(D_r)_{ij}$ is one for a contact separation of $r$, zero otherwise. The calibration predicts this relation. The test compares it with actual counts in all eighty journals, including the two final collections at offsets 10 and 11. The counts from different listeners are compared after settlement, with no assertion of simultaneity.

### Two disjoint groups

Use the two [planned panels](PATCH_PLAN.md) of ten listeners. For **each** choice of eight in a panel, the first ten rows of counts per listener give a square matrix with eighty columns. The [check](patches.py) constructs a left inverse modulo 1,000,003 and verifies the product exactly. This proves full rank over the reals. For binary inputs recovery modulo the prime is exact. No appeal to a small numerical singular value enters the result.

* Losing any two reports leaves an invertible system. Conversely, for unrestricted real amplitudes fewer than eight listeners cannot suffice even with all twelve counts. Every listener's sum is the same total, so seven give rank at most $1+7(12-1)=78$. With eight listeners fewer than ten counts each give fewer than eighty numbers. The bounds concern linear counts and unrestricted amplitudes.
* If two binary fields agree at any eight listeners, they agree everywhere. Distinct fields therefore differ in at least three reports. One listener can supply arbitrary wrong counts within the accepted format and the original field remains uniquely determined. Try eight at a time and require agreement with at least nine. Invalid formats are outside this error model.

For each of sixteen ordinary releases, compare the two reconstructions before checking all counts. All 1,440 choices of eight give the same field on their respective run. Each of 320 single-report changes was located and corrected. These tests reuse observations. They are deterministic checks of a classical code, with no claim of independent trials, physical error rates or protection of quantum states.

## 2b · Nearby listeners

Put every listener within two contacts of the centre on the panel. There are ten. The first ten counts of each listener give rank 80 at the sixty centres in the fivefold groups and 79 at the twenty singleton centres. The tests give lower bounds by exact elimination and upper bounds at each deficient centre by a nonzero **integer** null vector, checked even on all twelve collections.

Each lost direction $z$ has six entries $+1$, six entries $-1$ and zeros elsewhere. For centre 3 the positive and negative supports are the two groups L and R in the plan, up to exchange. At either group, choose the opening opposite to the first request at each marked author and on that request elsewhere. Every mark then gives a negative first verdict for either pole sign. Preserve every question and every conditional probe. The kernel settles each complete run. Both fresh preparations give identical local counts for L and R and identical pooled counts in all twelve fivefold groups, throughout delivery. The original signed books still distinguish the placements.

### One bit is necessary and sufficient for this binary ambiguity

Let $h$ be a deficient centre, $i$ a neighbour and $j$ either of $i$'s two other neighbours. At collection 5 of $i$, retain the parity of the marked new author seals also reachable through $j$ along a shortest contact path. The row is

$$
b_k=(D_5)_{ik}(D_4)_{jk}.
$$

The detector can use its own new seals and the calibrated contact map. An independent check intersects the actual fresh seals at $i$ with the collection at $j$. For all twenty centres and all six choices the exact check gives $|b z|=1$. Distinct binary solutions differ by $z$ or $-z$, since the kernel is one-dimensional and every nonzero entry of $z$ is a unit. One parity therefore separates them. The two preparations show that zero additional bits can fail. The centre's own three corresponding directions give zero contrast at **every** offset.

For centre 3 take $i=0$ and $j=4$. The bit was 0 on L and 1 on R in both trials. This is a distinction between routes on the contact graph. A physical angular reading needs independent calibration.

## How much of the field do the twelve groups keep?

Let $X$ indicate membership in the twelve fivefold groups. For any one signal per author put $H_r=X^\top D_r$. These pooled counts have joint rank 40. The first three collections have rank 35. Four suffice for all twelve. The [exact operator identities](test_transport.py) use the neighbours and opposites of the recovered groups. For instance the last six counts are the first six in reverse order with opposite groups exchanged. The prepared pair 0 and 6 gives the same first three pooled readings as 1 and 4, then differs at collection 3. This proves that the fourth can matter even for binary signals.

For the leading rank-three projector $P$ of [the second arrivals](README.md), set $Y_r=H_r^\top P$ and $q=\sqrt5$. Three spatial triplets suffice for its full history. They can be taken as

$$
V=Y_0,\qquad W=Y_1-2V,\qquad T=Y_2-2W-(2+2q/5)V.
$$

Their column spaces are mutually orthogonal and their squared Grams are $5P,(5+2q)P,(6+2q)P$. Thus their common span has dimension nine. Exact identities express all later projected readings in this span. The number nine is a lower bound for a linear spatial representation with the collection index given. It gives no autonomous evolution law or calibrated frequency.

## 1 · What actually changed at a second author?

The [intervention](pulse.mjs) reverses home 0's opening on the calibration run. Identical tapes elsewhere make this a calculation on the law. Each of home 0's three replies changes its first sign and verdict, preserving its request and second sign. No other author changes a reply. All 79 other homes first encounter a changed prefix one collection before the author's own seal arrives. The first page goes to each neighbour, once directly and twice as part of a longer prefix. A shortest path to the author ends through a neighbour, proving that one-step difference.

In v1 an author's next input uses its own earlier verdict and its next fixed question. The questioner returns the product without consulting its own direction. Neither operation reads another home's independent history to form a new answer. Induction therefore gives the same restriction on every ordinary tape. A proposed interaction has to change what another author answers with a fresh probe. Recoverability of copied pages alone cannot establish that effect.

## Replay

Set `KERNEL` as in the [book replay](README.md#replay). The script compares the independent Python journals, counts, bits and digests on all twenty-two settlements. The tests verify the aggregate SHA-256 from the Collider runs.

~~~sh
d=model/candidate_laws/janus/split_reader
out=$(mktemp)
{
  node "$d/books.mjs" "$KERNEL" 44110000 16 patch
  for seed in 44111000 44111001
  do
    node "$d/books.mjs" "$KERNEL" "$seed" 1 patch 17,25,37,46,50,62
    node "$d/books.mjs" "$KERNEL" "$seed" 1 patch 14,30,34,41,53,57
  done
  node "$d/books.mjs" "$KERNEL" 44111002 1 patch 0,6
  node "$d/books.mjs" "$KERNEL" 44111002 1 patch 1,4
} > "$out"
python -m model.candidate_laws.janus.split_reader.patch_replay "$out"
node "$d/pulse.mjs" "$KERNEL" 2012 0
python -m pytest -q "$d"
~~~

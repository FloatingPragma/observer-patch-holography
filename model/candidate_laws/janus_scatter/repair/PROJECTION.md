# Can one missing contrast select all the fresh records?

**Janus Scatter · Routed control · 2a · Observer measurements.** Within the class below, yes. Require the average directional comparison to lose at least one signed contrast, and require a positive response on oblique axes. With certain repeats, fresh uniform questions and the given sign service, a weighted entropy comparison then selects the whole distribution of new words. The conditions concern an average over all the repairs. They do not specify the weight of an individual port or require independence between the answers in one word.

This is an instance of the finite [information projection specification](../../../../Lean/ObserverPatchHolography/CoreAxioms.lean#L163) for a declared observer cover. It leaves the choice of cover, constraints and reference open. The final law remains open.

[Service and controls](README.md) · [Test plan](PROJECTION_PLAN.md) · [Reader](projection.py) · [Counts](projection.json) · [Checks](test_projection.py)

## What is compared

Fix the 20- or 80-home chart and the ordinary independent opening. Work with ideal independent random choices. One outcome consists of all the public words through settlement. Hearing, copying and the final receipts are deterministic. Keep the [sign transport](../CAPACITY.md) and [routes](../AXIS.md) of the Routed control. Every sign mask and verdict is allowed in the raw space, even a reversed answer to a repeated axis.

Each active comparison site $v$ is one author at one local entry. The observer at that site can extract the following block from its book.

* Its three incoming signed directions, three decoded signs and the current route.
* Its word with six requests, verdicts and signs, including the three first-page mask choices, one per pair.

An incoming direction is the request multiplied by the verdict. The input of a second comparison is the signed answer to the first in the same pair. The two signs on a page are fixed by the verdict and the second sign. Observers know the chart, service and common booking convention. One block omits the rest of the journal.

Let $R$ be the reference on full books with independent fair verdicts everywhere, three new independent fair masks per entry and independent uniform requests. It has positive probability on every raw book. Let $L$ be the Routed law. Denote restrictions to the blocks by subscripts $v$. Both sets of restrictions come from complete books on the same chart, so shared data agree under restriction. These statements concern distributions of records, not access to a simultaneous physical state.

## The feasible class

Keep the opening law fixed. Each site uses a kernel from the stated inputs to a word. It may depend on the author and local entry. It may correlate the outputs within a word. Conditioned on their recorded inputs, sites use fresh private randomness, in the sense that the book law factors as the opening law times these kernels in dependency order. This excludes hidden coordination between sites. The blocks determine such a law. Their marginals give every conditional kernel on inputs of positive probability. Induction from the opening gives agreement on each prefix and therefore on all books. Zero-probability inputs have no effect.

Require every new question to have a uniform axis given its own input, and the appropriate verdict on repeating an axis in either orientation. Give sites arbitrary fixed positive weights $w_v$. To form one pooled comparison, sample a site with probability proportional to weight and a page uniformly within that word. Write $c$ for the average of $w\,\mathrm{sign}(p\cdot q)$ on oblique questions with input $p$, request $q$ and verdict $w$.

Randomize the chart of the sampled pair by a uniform proper icosahedral turn. Reverse request orientations along with the recorded verdict when choosing representatives. On six representative axes the table of mean verdicts oriented to the input has the form
$$
G=I+c S,\qquad S_{ii}=0,\quad S_{ij}=\mathrm{sign}(p_i\cdot p_j)\quad (i\ne j).
$$
Indeed the proper turns act transitively on ordered pairs of nonparallel axes. The two antipodal conventions change the signs of both corresponding rows and columns. This is a symmetrized reading. Individual authors need not have symmetric response tables.

Require $c>0$ and at least one nonzero vector in the kernel of this pooled table. This is the loss of a signed contrast across the six axes, beyond identifying antipodal pairs. It is an extra design condition. To see the constraint, use the actual six representative unit vectors. Their outer products sum to $2I_3$ by icosahedral symmetry and trace six. Their Gram matrix $H=I+S/\sqrt5$ therefore satisfies $H^2=2H$, giving $S^2=5I$. As $S$ has zero diagonal, the two eigenvalues have equal multiplicity. The only possible positive coefficient is $d=1/\sqrt5$. The table then has rank three. Finite counts can test the coefficient to a tolerance. They cannot establish an exact zero eigenvalue.

## Why the service realizes the constraint

The [stopped counter](walk.py) starts at one and takes equiprobable stop, up and down decisions. Stop marks the draw. Reaching zero ends it without a mark. The probability $z$ of no mark obeys $3z=1+z^2$ by conditioning on the first step, since descent from two requires two successive descents by one. The admissible root is $(3-\sqrt5)/2$. The probability of still making choices after $k$ steps is at most $(2/3)^k$.

Use the requested axis precisely when a fair bit is set and the draw marks. Otherwise use a uniformly selected different axis. Its orientation is chosen to give the required second pulse sign. Reversing the pole reverses both reports and leaves their product unchanged. An aligned question gives certainty. For an oblique question the requested pole gives an oriented agreement. The five other axes have mean oriented agreement $1/5$ by the same sign table, since $(I+S)^2=6I+2S$. Thus the oblique mean is
$$
(1-z)/2 + (1+z)/10=d.
$$
This reproduces the [Janus verdict probabilities](../../janus/MEASUREMENTS.md#the-full-page) with the signed masks required here. The use of a common pole for each pair of pulses and the counter rule are supplied. Uniform questions and fair choices are idealizations of the seeded service.

## The weighted minimum

At each site the input law is identical under $R$ and $L$. To see this, condition on the complete transport of decoded signs and the three mask choices at every site. This fixes all routes independently of directions. At opening, the signed directions are independent and uniform. For $L$ a single fresh comparison takes $p$ to signed direction $b$ with probability $(1+p\cdot b)/12$. This is doubly stochastic. Under $R$ the result is uniform. At every active entry the three paths per home use fresh independent probes and requests. The second answers pass by a permutation to the next inputs. Induction preserves the product uniform distribution of directions at each entry. Here indexing by entry is a way to evaluate a dependency graph, with no clock interpretation.

Consequently the probability ratio on one block is exactly
$$
\frac{L_v}{R_v}=\prod_{\text{six pages}} (1+w\,p\cdot q).
$$
The masks have the same probabilities. Aligned reversals have zero weight under every feasible law. On the remaining support the logarithm has one aligned value $\ln2$ and two oblique values $\ln(1\pm d)$. The weighted average counts of these three classes are fixed by uniform axes, certainty and the single pooled contrast. For any feasible law $P$,
$$
\sum_v w_v D(P_v\Vert R_v)
=\sum_v w_v D(L_v\Vert R_v)+\sum_v w_v D(P_v\Vert L_v).
$$
Indeed the difference between the two divergences for $P_v$ is the expectation of the log ratio, and its weighted sum is fixed. Each weight is positive, so equality at the minimum forces every block to agree. The determining property above then gives $P=L$ on full books.

With equal weights the product of the same conditional likelihood ratios over the sites is also the full book ratio. The analogous identity for one divergence on the entire book holds even if alternative books use hidden correlations, subject to the same pooled constraints. This last assertion concerns a different objective. Local block marginals alone need not identify such correlations.

## What changes if a condition is removed?

Without the missing contrast condition the fair reference, restricted to certain repeats, costs just $(\ln2)/6$ per page. It uses fair verdicts on oblique questions. If strict positivity of the oblique contrast is retained, laws with arbitrarily small positive contrast approach this cost. The unqualified maximum of randomness does not select the observed table.

Conversely, single-response counts alone do not ensure minimum divergence. For the first pages of two different pairs at a site take $B=0$ on aligned axes and $B=w\,\mathrm{sign}(p\cdot q)-d$ otherwise. Multiply the site's probabilities by $1+\lambda B_0B_1$ for $\lambda=\pm1/4$. The factor is positive. Conditional on the inputs and requests each residual has mean zero and the two pairs are independent under $L$. Integrating out either pair therefore leaves the other's full response unchanged. These are feasible correlated kernels with a higher objective. The calculation distinguishes the minimum from fitting a table of mean signs.

## Observer check

Replaying the complete Routed books, each home uses its received directions and its own six answers, including the setting and verdict. Count each authored answer once. There were no reversed answers to a repeated axis. Compare the oriented mean on oblique questions with $d\approx0.44721$. The expected log ratio against fair verdicts per page is
$$
\tfrac16\ln2+\tfrac5{12}\left((1+d)\ln(1+d)+(1-d)\ln(1-d)\right)
\approx0.201885.
$$

| Homes | Aligned | Oblique | Oblique mean | Log ratio per page | Lead over negative correlation | Lead over positive correlation |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 76,794 | 384,006 | 0.44638 ± 0.00478 | 0.201543 | 1,374.15 | 986.78 |
| 80 | 226,110 | 1,125,570 | 0.44619 ± 0.00280 | 0.201835 | 4,193.16 | 2,723.89 |

All four log leads exceed the [planned threshold](PROJECTION_PLAN.md) of $\ln80$. The conditional likelihood argument uses products across actual directed dependencies. It requires no independence between an input and the comparison that generated it. Under the ideal law each fresh request has the same chance of alignment and the same conditional oriented verdict distribution on oblique axes. The mean bounds use those constant probabilities. Neither check identifies a reference, a measure of heat or an independent physical clock.

## What a quantum description can predict here

For fixed incoming sign labels let $P_m=(I+m\cdot\sigma)/2$ on a two-dimensional complex space, with $\sigma$ the Pauli matrices. For each of the three pairs let $m_i,b_i$ be the two signed answers. A valid new word has the required route and mask products. Its operator for the directional records can be written as
$$
V=\frac{1}{\sqrt{8\cdot12^6}}\bigotimes_{i=0}^2 P_{b_i}P_{m_i}.
$$
The three mask bits and six questions account for the normalization. Sum $V^\dagger V$ over the two verdicts per request in reverse order, then over questions and masks. The result is the identity. For preparations $\bigotimes_i P_{p_i}$ the trace of $V\rho V^\dagger$ gives precisely the complete new word probability, including the signs. Carry the classical label data separately and permute the second answers by the known route. Iteration then predicts new words on every path. This construction uses the verdict law selected above. It places no amplitudes in the executable service.

This representation is compatible with a classical reader of the same words. The demonstrated preparations are lotteries of port directions with classical labels. The calculation does not supply arbitrary states, every quantum effect, a reversible phase evolution or a proof that this is the only update. It does not compress an earlier journal or a forwarded copy into the three directions.

## Replay

From the repository root with the [same kernel](README.md#replay) run

~~~sh
m=model.candidate_laws.janus_scatter.repair
python -m "$m.projection" "$KERNEL"
python -m "$m.projection" --report
~~~

Both complete series matched the earlier digests and independent Python settlement. The [archive](projection.json) counts oriented verdicts in the order negative aligned, negative oblique, positive oblique, positive aligned. The pair table uses signed codes ±2 for aligned and ±1 for oblique, followed by multiplicity.

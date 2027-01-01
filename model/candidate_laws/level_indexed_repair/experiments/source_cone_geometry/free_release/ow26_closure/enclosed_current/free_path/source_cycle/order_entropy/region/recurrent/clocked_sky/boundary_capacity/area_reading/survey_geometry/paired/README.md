# One more payment reads a change hidden from four individual lists

On a Level 2 aperture, observer 33 marks a purchase by paying its collector through door 0. On the next single grant at 0, **how often does 7 pay through door 0?** The answer changes from 10/36 to 19/72 even though each home's local record of the first purchase has the same distribution. If 7 merges the two numbered collector exits on the probe, even the joint distribution of all four signed words over both purchases agrees. The numbered ticket distinguishes the preparations.

This is a retrospective 2a/2b test. The law produced every paired payment. We chose how often to sample each recorded opening. The comparison measures a source of entropy variation in a specified record algebra. Its contribution to gravitation remains open.

### Preparation and controls

Use the [four-home survey](../../../../../README.md), seed 2026 with reversed inlet priority. The homes compare signed issues and receipts on their own books, using the cuts between single grants. The clock at 33 selects the marks. A trial counts one mark followed immediately by a purchase funded at 0. No conversion to elapsed time enters.

The [single-grant census](../../common_receipts/forecast.py) identifies 36 eligible combinations of four opening doors and first buyer among 54 recurrent openings times four buyers. Select by those keys and the two funding entries, without reading the probe outcome. Take the earliest available trials per key in each archive. Purchases never overlap. The three samples use distinct banks. This is a deterministic comparison on known histories, with no assumption of independent random draws.

| Bank after six warm-up grants | First purchases searched | Copies per key before adjustment | Probe hits at 7 | Modular term (nats) | Joint entropy change (nats) |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Reference](../../../../continuous/books.json.gz) | 864 | 1 | 10/36 | 0 | 0 |
| [Adjusted](../../../fixed-books.json.gz) | 3,456 | 2 | 19/72 | +0.004954 | +0.000607 |
| [Stronger control](../../../active-books.json.gz) | 5,400 | 1 | 9/36 | +0.009908 | −0.007961 |

In each adjusted sample give one extra trial to openings 0122 and 0002 and one fewer to 0022 and 0102, all funded at 33. Digits give the next doors at (0,7,33,65) before the first purchase, obtained by advancing each last issue once modulo three. The four cases have closing words 0001, 2201, 0201 and 2001 respectively. Each home's joint histogram of opening door, complete signed word of the first purchase and closing door is unchanged. So are the distributions of first donors and routes. Earlier histories and the joint openings are distinguishable.

### What the next receipt predicts

Let $(X,Y)$ be the last doors at 0 and 7 at the mark. Home 0 cycles through (33,7,65). Its probe goes straight to 7 only when $X=0$. Otherwise it pays 33, which now exits at door 1, or pays 65, which exits or sends it back to 0 and then 33. At 7 the cycle is (collector, collector, 0). The grant arriving from 0 exits at door 0 just when $Y=2$. If it returns to 0 it next goes via 65 and cannot visit 7 again. Thus **the hit is exactly the event $(0,2)$**. We check this on all 36 settings and read the actual probe ticket separately.

Let $p$ be the pair histogram, $q$ the probe hit fraction and $p_*$ the [balanced reference](../modular_cost/README.md). Its counts by row are $(7,7,10),(3,3,0),(2,2,2)$ out of 36. At fixed row totals only cell $(0,2)$ differs in reference price from its row peers on the support. Hence 7's probe alone predicts the modular term
$$
j=\Delta\langle-\log p_*\rangle=-\log(10/7)\,\Delta q.
$$
Both marginals stay fixed, so the [one-list lemma](../../../../../../../../../../../../../../../../../../cosmology/oph_dark_matter_paper.tex#L202) gives $\Delta H(X,Y)=-\Delta I(X;Y)$. The [finite first law](../modular_cost/RecordedFirstLaw.lean) gives $\Delta H=j-D(p\Vert p_*)$. At the larger change the relative entropy exceeds the modular term. The replay certifies both signs by comparing rational products before rounding. The probe reads the linear term. Recovering the finite change also requires the distribution or a restriction such as this one-parameter family.

### A second prediction for 33's area survey

Restrict to marks **funded by 33**, a fixed share $21/36$. Let $\delta=(36/21)\Delta q$. Other buyers have unchanged pair histograms. In the [last-payment survey](../README.md) a bond means either end last paid the other. The 7 and 33 bonds occur together exactly at $(0,2)$ on this donor class. Hence the probe predicts their joint frequency $1/7+\delta$, or **5/42** on the adjusted bank. The signed path from 0 to 7 crosses the 33 spoke with mean $2/7-\delta$, while the reverse entry stays $2/7$. The replay checks the path identities on all 21 trees. Any nonzero change breaks symmetry of this matrix.

Even discarding the signs leaves a test. The four closing words above change only the two pair frequencies for (7,33) and (7,65), by $\delta$ and $-\delta$. The three singles stay $(11,9,11)/21$, the third pair stays $1/7$ and the triple stays $1/21$. Substitute the pairs $(1/7+\delta,5/21-\delta,1/7)$ in the survey's determinant test. It gives
$$
R=(p_{123}-B)^2-4c_{12}c_{13}c_{23}
=\delta(1036\delta-64)/3087.
$$
One covariance is constant, so three exact evaluations determine the quadratic. Each adjusted setting starts at weight $1/21$ within this donor class. Thus $|\delta|\le1/21$ along the entire exchange, and only zero admits a real Gram matrix. Positive $j$ gives $R>0$, excluding even Hermitian Gram matrices since the real part of the cyclic product cannot exceed its magnitude. At 19/72 the residual is $19/27783$.

The unchanged triple count therefore cannot certify fixed proper volume. This excludes interpreting these reweighted frequencies as simultaneous squared lengths, areas and volume. A physical area, independently measured stress and a law selecting the exposure weights remain separate premises.

Run `python3 -IBS check.py` here. The replay uses the archived payments and the Python standard library.

[All weighted openings](RECIPROCITY.md) give a sharp bound on the error in the signed survey. Two more selections of paid tickets attain the bound and test what the survey misses.

# Two blind homes recover both signs

**All 64 new pairs were read correctly.** In Janus Crossing, homes 43 and 51 can compare two bits each and learn both launch signs of homes 74 and 76. Separately they cannot even tell whether the authors agreed. One delivery earlier the joint reading also fails. Changing the background removes the joint signal at the tested entry.

The need for both books gives a way to make the entropy change scale like the fourth power of a length in the [statistical survey](RULER.md). With the bin fraction read as a relative area, the match with the leading area term holds by construction. **The next term rules out an exact common calibration at sufficiently small radii.** The observer comparison, sorting rule and interpretation as a region have different standing. [Janus](../janus/README.md) is the reference candidate. The final law remains open.

[Plan](REGION_PLAN.md) · [Reader](region.py) · [Receipts](region.json) · [Checks](test_contrast.py) · [Area calculation](area.py)

## 2a · What reaches homes 43 and 51?

Use the 80-home [two-sender experiment](CONTRAST.md). Keep the entire book from opening through the third delivery after launch. Home 51 is three contacts from 74. Home 43 is three contacts from 76. The receivers are four contacts apart. These are counts on the supplied chart.

The pair was selected in an exploratory search. The [checks](test_contrast.py) use the measured responses to all 80 single launches in each arm. They examine every pair of homes individually blind to the three contrasts through each of entries 0 to 3. Only 43 and 51 at entry 3 in the original arm can recover both signs. The packet ranks at that entry are 18, 18 and 32 together. In the changed arm they are 15, 15 and 27 together, with all three views blind. The [quotient calculation](RULER.md#2a--what-can-the-reader-learn) covers all possible launch masks on this preparation.

For each sign, express its bit as a sum of measured rows of the two books. Each receiver evaluates its part locally. The [four masks](region.json) are in author order, then receiver order. The [packet order](contrast.py) starts at launch, with the last incoming bit in the least significant place. Reading the two local results together by exclusive or gives both author bits. Under a uniform launch, conditioning on either book leaves four equally likely pairs. Thus a message that always lets one receiver decide needs at least four values. Two bits attain the bound. Exchanging these messages is a proposed comparison. The settlement supplies the books.

**Fresh test.** Freeze the masks from the single launches. Give the readers no launch labels, seeds or sender books. On seeds 14628000 through 14628063, compare their answer with both recorded sender products. All 64 matched. The [mixtures](REGION_PLAN.md) balance the four sign pairs. They test decoding and do not estimate the reference agreement rate. The packet list is the same linear function of the launch for every draw, so a miss could only come from an error in the decoder or the code.

**Can any other part of the book give the answers away?** As a follow-up, hold the draws of release 47 fixed. In each arm change the sign at 74, at 76 and at both, allowing the other launch bits to vary. Find the changes from the single-launch calibration. Require identical whole books for 43 alone at entry 3, then for 51 alone there, then for both together at entry 2. In the changed arm also test both together at entry 3. The [21 matched comparisons](matched.json) all preserved every field of the stated prefixes, including the opening signs used below. These are checks on the law. Each block starts with its baseline. The three changes in each view follow in the order above. The seed stays fixed within the block and the legal schedule cycles with the index.

## 2b · A response at three resolutions

**Sorting rule.** From each receiver's own opening triple take the first signs of pages two and three. These sort the book into one of four bins. The corresponding signs from the second triple split each bin into four. Preserve every bin, including empty ones, and both identities when the books meet. Consider the entropy of **one specified bin** at each depth $k=0,1,2$ across repeated releases. Pooling all bins would recover both books at every resolution.

Under the ideal Janus draws each successive raw first sign is fair conditional on the past, by antipodal symmetry of the pole. The opening [controller](../janus_carry/law.py) reverses only the first page when it needs to correct a product. The four recorded bits are therefore independent fair signs at each home, independent between homes and of the launch. Conditioning on these bits leaves the first products, relative requests and their linear response unchanged. It fixes a subset of the free signs in the [complete word count](CONTRAST.md#which-entropy-changes).

Write $q=4^{-k}$ for the probability of one book entering the bin. An empty bin has no information. A single book is blind. Together the books disclose both signs. Sorting uses distinct records at the two homes. The bin entropy is therefore

$$
S_k=q^2 H(p)+\mathrm{constant}.
$$

This holds throughout the three-coordinate family. With one common label copied to both receivers, the varying part would be $qH(p)$. Across the fresh tests the receivers met in the **same** bin 64, 13 and 4 times at successive depths. The corresponding expectations are $64q$, since any bin may contain the pair. For a specified bin the probability is $q^2$. The [enumeration](test_contrast.py) checks both sorting rules on all 256 pairs of labels.

**What has to be supplied?** Interpret the bin fraction as a relative area and set $\ell_k=\ell_0/2^k$. This identifies $q^2=(\ell_k/\ell_0)^4$. No length appears in the decoder. A different relation between bin size and observer range would change the comparison. The sorting rule is an analysis choice and supplies no spatial adjacency.

Use the survey of single complete books at entry 3 of the original arm for the metric. Use the paired regional reader for entropy. Keeping these two instruments distinct matters. A fixed paired view alone gives constant curvature. At volume $4\pi\ell_k^3/3$, the leading varying part of entropy plus $\eta$ times area is

$$
q^2\bigl[H(p)-\lambda R\bigr],\qquad \lambda=2\pi\eta\ell_0^4/15.
$$

Thus every gain in the [early interval](RULER.md#an-early-ceiling) gives the same strict local maximum at all three depths. It passes the [two-radius implication](../janus/survey/Calibration.lean#L39-L50) for the leading coefficients. The identification above gives both terms the same factor $q^2$, so this agreement follows from it and is no independent test. The law has yet to select the gain, the high-agreement preparation, a physical area or a common proper volume.

## Does the calibration survive finite radii?

**No in the small-radius limit for this test.** At the same reference the next area derivative has a definite sign. It cannot be absorbed into the same gain at two resolutions.

Let $R$ be scalar curvature, $N$ the squared norm of Ricci and $\Delta$ the trace of the covariant Hessian. [Gray and Vanhecke, Theorem 3.3](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/6254-11511_2006_Article_BF02395060.pdf) give the geodesic ball volume. In dimension three the squared norm of the curvature tensor is $4N-R^2$. Thus at geodesic radius $r$,

$$
V(r)=\frac{4\pi r^3}{3}(1+A r^2+B r^4+O(r^6)),\qquad
A=-R/30,\qquad B=(8R^2-4N-18\Delta R)/12600.
$$

Set $V(r)=4\pi\ell^3/3$. Then $r/\ell=1-A\ell^2/3+(4A^2/9-B/3)\ell^4+O(\ell^6)$. Evaluate $V'(r)$ at that radius. The boundary area is

$$
\mathcal A_\ell=4\pi\ell^2(1+A\ell^2+Q\ell^4+O(\ell^6)),\qquad Q=5B/3-11A^2/9.
$$

**Sign check.** Along the fair-author line use coordinates with basis $(1,1,0),(1,-1,0),(0,0,1)$. Write $g_+,g_-,b$ for the diagonal entries of the metric and $a_+,a_-,d$ for their logarithmic derivatives along $z$. Sign reversal and exchange make Ricci diagonal as well. The symmetric cubic gives sectional curvatures

$$
K_{+-}=-a_+a_-/(4b),\qquad K_{\pm z}=a_\pm(a_\pm-d)/(4b).
$$

The three Ricci eigenvalues are the sums of the two curvatures incident on each axis. The Hessian metric has lowered Christoffel symbols $\partial_i g_{jk}/2$, so

$$
\Delta R=R_{++}/g_++R_{--}/g_-+
\bigl(R''-(a_++a_-+d)R'/2\bigr)/b .
$$

The [exact calculation](test_area.py) gives, with $t=z^2$,

$$
Q'=-\frac{256z(32204800 t^3+442150784 t^2+126782000 t-289638125)}{189(25-16t)^5}.
$$

The polynomial in parentheses is positive at $t=81/100$ and increasing for positive $t$. Thus $Q'<0$ on $0.9<z<1$. As a control the full pair metric on a sphere of radius two gives the constant $Q=-3/2800$.

**Consequence.** The metric is analytic in the interior. On the compact interval $0.989\le z\le0.991$ the normal-coordinate expansion and its first derivative in the centre are uniform for sufficiently small radii. This follows by Taylor expansion of the smooth volume density in normal coordinates, followed by smooth inversion for $r/\ell$ near 1. Hence

$$
\frac{\partial_z\mathcal A_\ell}{4\pi\ell^4}
-\frac{\partial_z\mathcal A_{\ell/2}}{4\pi(\ell/2)^4}
=\frac34 Q'\ell^2+O(\ell^4).
$$

The right side is strictly negative for sufficiently small positive $\ell$. The corresponding normalized entropy derivatives coincide exactly. Stationarity at both resolutions with one positive area gain is therefore impossible on this interval. This is an asymptotic exclusion. It gives no numerical cutoff or verdict for larger balls. Any repair of this particular calibration needs a further response in the regional entropy, a different ruler or a different relation between sorting and volume. The test measures no stress, proper time or mass.

## Replay

The [receipts](region.json) give SHA-256 digests of the authored pages and complete books. The [collider](collider.mjs) checks the fresh streams against the same [kernel pin](README.md#replay). Python also checks delivery and scoring.

~~~sh
python -B -m model.candidate_laws.janus_crossing.region
node model/candidate_laws/janus_crossing/collider.mjs "$LDC/docs/kernel"
~~~

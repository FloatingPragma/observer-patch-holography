# A binary agreement and three independent sign comparisons

**Result.** Among symmetric binary readers of paired H labels that retain every test between opposite drives, the first agreement is the unique shortest reader. Separately, six unpooled sign histograms at one shutter predict a transverse area contrast of **$-5.446\pm0.206$ parts per million**. Two fresh marks give $-5.447\pm0.015$ and a single mark gives $-2.723\pm0.011$. These are distinguishability and renewal measurements on a prepared observer instrument.

[Plan](PLAN.md) · [Central reference](../coincidence/CENTRE.md) · [Generator and reader](survey.py) · [Receipt](counts.json) · [Tests](test_survey.py)

## 2a · What information can two reports retain?

On Level 202 Holographic World [fork 204](../coincidence/README.md), campaign `20261216-v5-r13952-02`, shot 0, the manifest SHA-256 is `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [six-home analyzer](../../sky/METRIC.md) has D,B,A,C,H,J at 1600534000 plus 782,777,730,731,728,776. Fresh matched copies use these same sites. Observer 0 (1597151118) and six peers can match their names. The binary active/blank reports of the H reader and the ternary answers from the DB receiver are distinct records. The archive supplies the opening. Counts here are simulated follow-ups.

**Minimum.** Give a reader fresh independent binary signs $S_j=\pm1$ in pairs, recording every sign including rejected pairs. Under the two drives the respective probabilities of $+1$ are $p$ and $1-p$, with $0<p<1$, $p\ne1/2$. Allow drive-independent random coins and adaptive stopping after complete pairs, almost surely finite under both drives and of finite mean at the fair reference. Require a binary answer symmetric under interchange of signs, informative and sufficient for these two alternatives. Operationally, the stopped tape must be reproducible from the bit by one randomization valid for either drive. Include no further drive-dependent side information.

For a stopped record, the likelihood ratio is $(p/(1-p))^{S}$ with $S=\sum_{j\le T}S_j$. Sufficiency forces the ratio to be constant for each answer. Indeed, the conditional laws of the tape for a given answer must agree under the drives. Equivalently, equality in relative entropy under the binary map forces this by the chain rule, since reconstructibility gives the reverse inequality. Symmetry then gives $S=\pm k$ for a fixed positive even integer $k$, up to exchanging the names of the answers. All finite stopped paths have the same support at the fair reference.

On the fair tape $E T=E S^2=k^2$ by orthogonality of the stopped increments with finite mean cost. The first hit of $\pm k$ always occurs after complete pairs. Its expected cost is also $k^2$ by the same argument, with finite mean from the positive chance of exit in each block of $2k$ steps. It precedes or equals $T$, so the two stops coincide almost surely. The minimum $k=2$ reads until the first equal pair. Its output is sufficient since its likelihood ratio takes only the two specified values. The active frequency and mean number of reports are
$$
 f(p)=\frac{p^2}{p^2+(1-p)^2},\qquad E_pT=\frac{2}{p^2+(1-p)^2}.
$$

This argument selects the rule **before clock masking**, without a target response coefficient. A single unpaired report can suffice if singletons are permitted. The proof concerns opposite drives, since for an unknown magnitude the duration itself can be informative. The [earlier slope bound](../../skywalk/GAIN.md) counts different raw offers. No losslessness is claimed when a missed coincidence replaces the answer by a fair coin.

## 2a · An exact finite distance comparison

Fix the booking, pilot, gain and aperture during a probe comparison. At opening probability $Q$, a sign analyzer $n$ of unit length has distribution
$$
 P_{Q,u,n}=\big(Q(1+n\cdot u)/2,\ Q(1-n\cdot u)/2,\ 1-Q\big).
$$
Here $u$ denotes the independent probe's signed means. Write $s_u=\sqrt{1-|u|^2}$ for interior probes and $A(P,P')=\sum_j\sqrt{P_jP'_j}$. The smallest affinity over analyzer directions, allowing even unequal gates, is
$$
 \min_n A(P_{Q,u,n},P_{Q',v,n})=
 \sqrt{(1-Q)(1-Q')}+\sqrt{QQ'}\sqrt{\frac{1+u\cdot v+s_us_v}{2}} .
$$
For $a=n\cdot u$ and $b=n\cdot v$, the conditional sign affinity squared is $(1+ab+\sqrt{(1-a^2)(1-b^2)})/2$. Apply Cauchy–Schwarz to $(u-an,s_u)$ and $(v-bn,s_v)$. Equality holds for $n$ parallel to $u/s_u-v/s_v$ or for any direction if the probes coincide. Arbitrary directions use [closure](../../sky/directions.md). Every optimum in this test is an exact axial word.

Thus for **equal** openings the optimized squared Hellinger distance $1-A$ divided by its value at $Q=1/2$ is exactly $2Q$ for any distinct pair. There is no small-step approximation. If $d$ is the round distance between $(u,s_u)$ and $(v,s_v)$ then $1-A=Q(1-\cos(d/2))$. Consequently the local information form is $Q$ times the unit round form, as in the [angular survey](../../sky/METRIC.md). Its relative $k$-dimensional volume element is $(2Q)^{k/2}$. Moving the shutter with the probe adds $dQ\otimes dQ/(Q(1-Q))$ to the information form by expanding the unequal-gate identity. This term starts at second order about a constant reference.

## 2b · Three axes against a withheld clock and a separate count of marks

Use the [centred shutter](../coincidence/CENTRE.md), sharp XY normal $(9,4,4,0)/7$, oblique setting $y=(7,7,-7)/16$, gain $7/128$ and opposite drives $\pm1/36$. The [reader](../coincidence/reader.py) uses a fresh central admission for each local score. In an independent exact check $b\cdot y=103/80$ and the positive drive gives $p=7549672937/15099494400$. On coincidence the first agreement sets the aperture. Otherwise open fairly. Record the cost of confirmation even on the latter trials. The two admission loss totals are separate. The calibrated reference tick rate $\beta$ gives coincidence probability $\beta\sqrt{(1-|y|^2)/2}$. Each local clock counts its own completed comparisons. Fresh independent flags use the calibrated marginal rates as in the [clock protocol](../coincidence/PROOF.md). Successive marks from one unreset joint history could be correlated.

Hold $y$ fixed. Send $u_\pm=e_Z/2\pm e_i/4$ separately for each $i=X,Y,Z$. Mix the native $+Z$ pole with weight $1/2$, the specified signed pole with weight $1/4$, and fair $Z$ otherwise. Each signal is conditional on completed preparation. The X herald succeeds with probability $1/2$, with retries upstream of the survey. Use the native routing and terminal analyzer $i$. The conditional affinities $A_i$ are $\sqrt{15}/4$ for X,Y and $(\sqrt{35}+\sqrt3)/8$ for Z. For each axis form
$$
 D_i=\frac{\sum_j(\sqrt{P_{+,j}}-\sqrt{P_{-,j}})^2}{1-A_i}
$$
from the actual ternary frequencies, without pooling or reversing the bins. Compare $\sqrt{\prod_{i\le k}D_i}$ to $2^{k/2}$ times the frequency that $k$ independent tallies all open before or on first return. Each tally checks a fresh opening, then on a miss stops with conditional return hazard $1/(2j)$ at step $j$. Its success probability is $Q\sum_{j\ge0}\binom{2j}{j}((1-Q)/4)^j=\sqrt Q$. The generator samples individual stopping categories and counts settings used, skipping subsequent tallies after a failure. This separate bank marginalizes internal confirmation retries. No affinity enters its draws.

| Positive drive minus negative, relative to fair reference, ppm | Ternary prediction | Independent marks |
|---|---:|---:|
| X length | $-2.724\pm.104$ | $-2.723\pm.011$ |
| XY area | $-5.446\pm.206$ | $-5.447\pm.015$ |
| XYZ volume | $-8.178\pm.280$ | $-8.171\pm.022$ |

The squared lengths from X,Y,Z give $-5.449\pm.206$, $-5.443\pm.206$, $-5.465\pm.149$ ppm. The held [clock bank](../coincidence/centred.json) gives $-5.443\pm.047$ from $4\nu^2/(1-|y|^2)$ using its tick fraction $\nu$. A fresh single H label in place of confirmation gives $-2.725\pm.016$ for the squared length. Discarding blanks gives zero drive contrast in the conditional affinity. A single mark and the single-label alternative both miss the measured area. Their mutual difference is unresolved.

**Errors and scope.** Use $N=2^{60}$ per histogram and grouped Bernoulli draws. The frequency width is $\sqrt{32/(2N)}+5\cdot10^{-12}$ with the [held bank's](../coincidence/forecast.py) own padding there. The exceptional probability is at most $128e^{-32}$ over fewer than 64 proportions conditional on the reference tape. This covers ideal independent sampling, allowing dependence between reported bin counts. Opening probabilities round to 14 decimals in the mark sampler. The per-tally tail after 64 settings is below $.501^{64}$. The rational cross-check of $p$ agrees within $10^{-14}$. The [reference interval](../coincidence/reference.py) has a separate coverage bound and induces less than $1.7\cdot10^{-11}$ total width in $Q$. The calculation takes endpoints through square roots, differences, absolute values and products. The generator checks the native polar responses before rounding to exact eighths. These bounds exclude implementation or physical calibration errors.

This measures a ruler per completed decision. Pairing, sufficiency, the independent gate placement, the mark protocol and the prepared probe family are apparatus assumptions. The two reports share an opening law. Agreement therefore checks its statistical geometry. A blinded return along these directions, timed independently of this gate, could distinguish a proper range change from a change of visibility alone.

From the repository root run

```sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.affinity
.venv/bin/python -B -m "$m.survey"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_survey"
```

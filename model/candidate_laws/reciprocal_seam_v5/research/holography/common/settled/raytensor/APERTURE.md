# One local disclosure for an interval of apertures

**Result.** Keep [the four pilots](panel.py) and all 57 settings. One monotone threshold per pilot orbit integrates **every quadratic profile**, including linear and constant terms, for concentric cuts of sine radius $37/50\le R\le1$. At $R=3/4$ the four probabilities in panel order are
$$
 (0.397970599,\ 0.217023310,\ 0,\ 0).
$$
The unmodified comparison gives $(0.451416230,0.028801092,0,0)$. Both of its positive gains have to change. In particular, discarding more of the original disclosures cannot suffice.

[Calculation](aperture.py) · [Receipt](aperture.json) · [Tests](test_aperture.py) · [Original registration](PLAN.md)

## 2a · What H can compare

Use the [Level 202 World opening](../../../../../cloud/receipts/level202-r13952/manifest.json) of fork 204, job 20261216-v5-r13952-02, seed 2026120202 shot 0. Its SHA-256 is e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. The [second bank](receipt.json) contains simulated follow-ups after the heralds, including all subsequent misses. The [matched terminal comparison](experiment.py) has seven joint categories for two opposite activations. One public view sees only its own D, B or blank. No source count, frame, energy or area measurement enters the thresholds.

Use [the H journal](../inclusion/README.md) with a station identifier, one independent ticket and the terminal label. H is 1600534556. All apertures use the same ticket for an offer. A hidden word projects to wait in every smaller cut. A visible word contains enough information to repeat the smaller test. The 57 settings require six address bits. With 24 fair DB bits, one visibility bit and two label bits this takes 33 bits per enclosing record, besides the shared calibration. This replay partitions each saved count by its **first** disclosure using a single multinomial draw. It models the ticketing and ideal data transfer. It does not simulate another physical transmission or introduce elapsed time.

On each intervention separately, conditional on disclosure, the label distribution is $(p/2,p/2,1-p)$. Its entropy in nats is $h(p)+p\log2$. The other intervention has $1-p$, so the binary entropy cancels exactly. The station and ticket law is fixed. Hence the entropy difference equals $\log2$ times the disclosed activation difference, including waits, at population frequencies. The replay measures the latter. The joint bookkeeping of both interventions is private.

For filter gain $d$ and terminal sign vector $d b$, the expected active difference times $18/d^2$ at station $u$ is
$$
 F_b(u)=|b|^2/6-(b\cdot u)^2 .
$$
The new comparison averages this signed reading with positive disclosure probabilities. Its predicted value divided by $K(R)=8R^4\sqrt{1-R^2}/(45\pi)$ is $|b|^2$. At the held reversed XY filter the [replay](aperture.json) gives the following values. Widths are rounded outward.

| input | $R$ | disclosed | predicted | original gain divided by desired gain |
|---|---:|---:|---:|---:|
| ray | .75 | 1.36712 ± .06908 | 1.37224 | 1.21216 |
| mixture | .75 | .65278 ± .07581 | .65306 | 1.21216 |
| ray | .875 | 1.38521 ± .06637 | 1.37224 | .77077 |
| mixture | .875 | .64588 ± .07285 | .65306 | .77077 |

All 132 comparisons pass, covering 11 filters, two preparations and six apertures. They share samples. For each filter and cut, let $w_j$ be the individual stationary weights, $\hat g_j$ the rounded acceptance fractions, $p_*$ the native single admission probability and $n$ the offers per station. The signed active difference is in $\{-1,0,1\}$. Conditional on comparison scores $Y,Y'$ its nonzero probability is $|Y-Y'|/2$, bounded in expectation by $p_*^2$ since each score requires two admissions. Independent ticketing gives the Bernstein half-width before dividing by $K(R)$,
$$
 \frac{18}{d^2}\left[
 p_*\sqrt{\frac{52}{n}\sum_j w_j^2\hat g_j}
 +\frac{104\max_j w_j}{3n}\right].
$$
The joint sampling exception is at most $264e^{-26}<2\cdot10^{-9}$ over both banks of inputs and ticket draws under the specified simulation. The replay adds the actual midpoint rounding error, bounded by $2^{-25}|b|^2$. This further analysis reuses counts. It supplies no independent validation of the physical calibration.

## 2b · Proof of the cubature

Write $N_r=\sqrt{1-r^2}$, $r=|u|$, $d\pi_*=4N_r\,d^3u/\pi^2$. The raw aperture score is $w_R(r)=[1-N_R/N_r]_+/R$. For $j=0,1$ its radial moments are
$$
 M_j(R)=\frac{16}{\pi R}\int_0^R r^{2j+2}(N_r-N_R)\,dr
       =\frac{16}{\pi R(2j+3)}\int_0^{\arcsin R}\sin^{2j+4}t\,dt .
$$
The second equality follows by parts. At one the moments are $1,1/2$. In [panel order](panel.py) let $z=(0,139,171,147)/256$ be the squared radii and $P_i$ the four orbit masses returned by the exact equilibrium design. Signed permutations average $\alpha+\ell\cdot u+u^\top H u$ to $\alpha+z_i\operatorname{tr}H/3$. Thus **all** required equalities reduce to
$$
 \sum_i P_i g_i=M_0,\qquad \sum_i P_i z_i g_i=M_1 .
$$
In particular $M_0/6-M_1/3=K(R)$ by one integration by parts. This proves the prediction for $F_b$ without using its form to choose the rule.

**First shells.** Put $a=\sqrt{z_1}$, $b_0=\sqrt{z_3}$ and $c=\sqrt{z_2}$. On $37/50\le R\le c$ set $D=M_1(\min(R,b_0))$ and
$$
 g_3=\frac{M_1-D}{P_1z_1+P_3z_3},\qquad
 g_1=\frac{D}{P_1z_1}+g_3,\qquad g_2=0,\qquad
 g_0=\frac{M_0-P_1g_1-P_3g_3}{P_0}.
$$
Until $b_0$ the two nonzero orbit gains are forced by support and the two moments. Even without orbit symmetry those two orbit averages are forced. For $0<R\le a$ the sole possible contributor with positive raw score is at zero, so no such rule can give $M_1>0$. Below $37/50$ extend the two active gains proportionally to their raw scores at each station, keeping the others zero. This supplies a continuous ordering down to zero with no exactness claim below $37/50$.

**Remaining shells.** Freeze $G_i=g_i(c)$. The unused masses $P_i(1-G_i)$ have total $U$, weighted mean $\mu$ of $z$ and variance $V$ after normalization. With $\Delta_j=M_j(R)-M_j(c)$ take
$$
 g_i=G_i+\frac{1-G_i}{U}
 \left[\Delta_0+(z_i-\mu)\frac{\Delta_1-\mu\Delta_0}{V}\right].
$$
The two equations follow by summing. At $R=1$ the increments are $U,U\mu$, so every gain ends at one.

**Positivity and nesting on the entire interval.** For $R<1$,
$$
 M'_j=\frac{16}{\pi R^2}\int_0^R r^{2j+2}(1/N_R-N_r)\,dr .
$$
Write $y=N_R$ and $s=M'_1/M'_0$. The increasing weight in parentheses gives $s\ge3R^2/5$ by nonnegative covariance under $r^2 dr$. Using $r^2/2\le1-N_r\le r^2/(1+y)$ gives
$$
 s\le R^2\frac{1/5+y/7}{1/3+y(1+y)/10}
 \le \min(2R^2/3,5/8).
$$
After clearing denominators the last two bounds reduce to positivity of $1/45-8y/105+y^2/15$ and $1/120-9y/112+21y^2/80+y^3/7$. Both quadratic parts have negative discriminant and positive leading coefficient. In the first branch the increments away from the centre cost at most $M'_1/z_1$ of mass per unit $R$, strictly less than $M'_0$ since $2c^2/3<z_1$. The same bound integrated from zero gives positive initial $g_0$.

At $c$, $G\simeq(.50731,.38331,0,.15036)$, $\mu\simeq.55560$, $V\simeq.04514$. The outward-rounded 128-bit check in aperture.py certifies unused positive mass on every orbit and
$$
 \mu-\frac{V}{z_2-\mu}<.154<3c^2/5\le s\le5/8<.636<
 \mu+\frac{V}{\mu}.
$$
The derivative in the last branch is therefore positive at $z=0,z_2$ and, after division by $1-G_i$, affine between them. This proves all gains increase where active, stay within $[0,1]$ and vanish outside the aperture.

**Station locality.** After calibration the sole input at station $i$ is the local raw score $w$. Invert the concentric score at $w>0$ by
$$
 R_i(w)=\frac{(1-z_i)w+\sqrt{z_i+(1-z_i)w^2}}{1+(1-z_i)w^2}.
$$
Apply $g_i(R_i(w))$, sending zero to zero. No report from another station is needed in this computation. For displaced balls use their own [local cap score](../inclusion/OFFCENTRE.md#the-comparison-and-inclusion-proof). It increases under inclusion even when centres change. The station function and common ticket preserve that order. Exact integration here covers concentric balls and arbitrary displaced **profiles**. Small displaced balls can miss every node. Radial quartics also fail at $3/4$.

**Physical extent.** The [conditional fixed-volume implication](../skywalk/README.md#conditional-fixed-volume-reading) equates this continuum functional on $d\sigma=F_b\,d\pi_*$ to $-\delta A|_V/(8\pi a_{\rm curv}^2)$ under its source, gauge and ruler premises. The [order-three walk](panel.py) has the distinct finite attenuation $4/27$ on the signed quadratic mode. Multiply the functional by that factor for its finite ruler. An uncentred input with nonzero net mass still needs a boundary condition or compensation for the closed walk. The moment theorem alone integrates that input. All cut operators work up to the hemisphere in their own charts. For full tilted rims in a single static patch one additionally needs $\gamma R<1$, hence $R<7/9$ across all eleven settings. The .875 test is chartwise. The stationary weights, orbit transforms, aperture calibration and chart are supplied. The H report is a measurable conditional comparison. A physical ruler response to the same source remains an independent premise.

## Replay

From the RER root with python-flint 0.9.0 available, run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor
.venv/bin/python -B -W error -m "$m.aperture"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_aperture"
~~~

The first command verifies the saved receipt. Add --write to regenerate it.

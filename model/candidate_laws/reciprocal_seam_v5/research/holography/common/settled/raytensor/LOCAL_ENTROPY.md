# Three sharp pilot signs read the local entropy slope

[Reader](local_entropy.py) · [Public counts](local_entropy.json) · [Tests](test_local_entropy.py) · [Angular instrument](LOCAL_PLAN.md) · [Local conversion](Local.lean) · [Collective comparison](PILOT_ENTROPY.md)

**2a · Three copies are necessary and sufficient at $R=3/4$** when H asks separate terminal questions on fresh pilots. Ask the same uniformly chosen axis three times at the same hidden station. If the answers differ, use an independent ticket to decide whether to show D, B or blank. Otherwise write wait. This measures the entropy of actual disclosed labels. No signed estimator gets to decide which individual reports are visible.

**2b · The raw triple predicts the central angular measurement before the ticket is chosen.** Under the one-exposure rule its normalized entropy slope in bits is exactly $7/32$ of the central log-length slope. This identity works for any centred intervention. Matching a fixed-volume aperture additionally uses the spatial response of the quadratic profile, an independently calibrated clock ratio and a choice of ticket. No physical area response is assumed measured.

## One response and two instruments

Use [the v5 World registration](README.md#2a--who-compares-what), Level 202 job 20261216-v5-r13952-02, shot 0, fork 204. The [opening manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256
~~~text
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a
~~~
All comparisons are simulated follow-ups. The [hidden ensemble](PAIRS.md) supplies 57 private settings with their stationary weights. Given the setting $v$, extra pilots are fresh and independent of the A,C activation. Neither the address nor a program duration reaches H (1600534556). The signed, gain-corrected activation change is $F_b=|b|^2/6-(b\cdot v)^2$ with zero mean. Each activation gives a fair D or B. The other alternative is blank.

1. The **local receiver** draws accepted offers using the transition $Q$, then uses the D,B and A,C bank of the complementary exposure pair exactly once per accepted report. Write $s_x=\sqrt{1-|x|^2}$. The action change on that bank is $k QF(x)$, including absences, for $k=\pi/4$. The independently [checked exit-four detector](../skywalk/GAIN.md) gives $h(x)=(4/k)s_x\,kQF(x)$. Exit four means that odd minus even reports first reach $+4$ or $-4$. Each report belongs to the receiver's own record. No common time step is used.
2. The **public disclosure** uses a fresh matched offer. H's only four symbols are D, B, blank and wait. For gate probability $e(v)$ the [exact entropy difference](PILOT_ENTROPY.md#what-h-records) in the source filter normalization is
$$
 L(e)=\frac{18(S_+-S_-)}{d^2\ln2}=\mathbb E[e(v)F_b(v)] .
$$
The two interventions have complementary conditional active probabilities among disclosures, so the binary entropy cancels. The sign bank and ticket are private. All extra-copy minima here count disclosure pilots per offer, independent of the source and clock overhead.

Write $z=|v|^2$. The central transition has density $Q(0,v)/w_v=(8-2z)/7$ relative to the prior. One automatic ticket in seven, otherwise two same-axis signs required to disagree, realizes half this density as an acceptance probability. Its mean is $1/2$. For three signs, the probability of seeing both answers on axis $i$ is $3(1-v_i^2)/4$. Averaging the axes gives
$$
 e_3(v)=\frac{3-z}4=\frac78\frac{Q(0,v)}{w_v}-\frac14,
 \qquad L(e_3)=\frac78 QF(0)=\frac7{32}h(0).
$$
The second equality uses only centring and the tested local response. Without centring there is an additional $-\mathbb E[F]/4$.

## Aperture and ticket

For the quadratic the [exact mode](README.md#2b--a-ruler-from-the-measured-angular-response) has gain $1/28$, giving $h(x)=s_x F_b(x)/7$ and $h(0)=|b|^2/42$. The [fixed-volume integral](REGION.md#a-displaced-aperture-reads-the-local-variation) for this third harmonic gives
$$
 -\frac{\delta A|_V}{8\pi a^2}
 =\frac45 R^4 s_R h(0)
 =K_{\rm local}(R)|b|^2,\qquad
 K_{\rm local}(R)=\frac{2 R^4 s_R}{105}.
$$
This is $3\pi/28$ of the corrected post-launch comparison, as in [RayLocal.oneHit, scale and aperture](Local.lean). The two normalizations describe different instruments. The source, spatial and clock assumptions of that conversion remain in force.

The raw triple gives $|b|^2/192$. Thus among independent thinnings of nonconstant triples the retention is forced to be
$$
 \lambda=192K_{\rm local}(R)=\frac{128}{35}R^4 s_R .
$$
Choosing this detector and matching it to the geometric functional are supplied. Even allowing separate retentions on nonconstant and constant triples fixes only their difference. At $R=3/4$, the ideal gain is $.00398634405$ and the ideal retention is $81\sqrt7/280=.76537806\ldots$.

For the actual replay use the [independent AC renewals](transverse.json). First disagreements among $2^{27}$ completed trials number 94,899,672 at the centre and 62,780,734 at the rim. The clock ratio estimates $s_R$ by the [renewal rule](ENVELOPE.md). Set the rational ticket to $(81/70)$ times that ratio, exactly $282513303/369054280=.76550610\ldots$. Its simultaneous Hoeffding interval is $[.76466,.76636]$, using $\sqrt{13/2^{27}}$ on each frequency. No angular contrast enters the ticket. The radius, rule and mapping of clock to aperture are calibrations. The ideal retention lies within the clock error, and the gate is far from the two-copy ceiling of $2/3$ in these units.

## Why three are minimal

Allow even adaptive single-qubit questions on separate pilots with classical memory and independent randomization. Any outcome effect has form $\nu(I+a\cdot\sigma)$ with $|a|\le1$, $\sum\nu=1$ and $\sum\nu a=0$ conditionally at each question. Average the three unit-axis targets. The scalar profile is $c=1/6-z/3$. By the [pilot moments](README.md#four-pilots-integrate-the-needed-moments-exactly), $\mathbb E[c]=0$, $\mathbb E[c\,vv^t]=-I/144$ and odd moments vanish. For an outcome path with vectors $a_i$ the reward relative to its reference probability $\prod_i\nu_i$ is
$$
 \mathbb E\left[c\prod_i(1+a_i\cdot v)\right]
 =-\frac1{144}\sum_{i<j}a_i\cdot a_j,\qquad m\le3 .
$$
An optimal gate can take at most the positive part. For two answers $D=a_1\cdot a_2$ has conditional mean zero and lies in $[-1,1]$. Hence $\mathbb E[(-D)_+]\le1/2$ in the reference law. Uniform-axis disagreement attains $1/288<K_{\rm local}(3/4)$.

For three, condition on the first two answers. The contribution $(a_1+a_2)\cdot a_3$ has mean zero and magnitude at most $r=\sqrt{2+2D}$. By convexity the largest conditional positive-part bound is
$$
 \tfrac12[(-D+r)_++(-D-r)_+]\le (3-D)/4 .
$$
Indeed $2r\le3+D$ and $D\ge-1$. Averaging gives at most $1/192$, attained by the nonconstant triple. These are sharp per-offer bounds. A collective two-copy singlet question would already give $1/192$ and permit the same thinning. That operation is outside the independent sharp questions.

## Held and blinded comparisons

The new draws randomize the sharp and independently mixed preparations before the public decoder. It uses the known filter bound, counts and clock ticket. The source identity enters only in verification. The three-sign and two-sign records share the same first two signs. The unthinned triple comparison is also retained. The table shows estimates of $|b|^2$. Divide the raw entropy slope by $1/192$, and the ticketed slope and two-sign control by the common measured $\widehat\lambda/192$. The latter control should thus read $2|b|^2/(3\widehat\lambda)$.

| Source preparation | Two signs | Raw triple | Ticketed triple | Independent central polar | Target |
|---|---:|---:|---:|---:|---:|
| Rest, sharp | $.87323\pm.02835$ | $1.00185\pm.02658$ | $1.00275\pm.03038$ | $.99841\pm.02942$ | 1 |
| Rest, mixed | $-.00168\pm.02835$ | $-.00418\pm.02658$ | $-.00218\pm.03038$ | $-.00109\pm.02942$ | 0 |
| Reversed XY, sharp | $1.19471\pm.05935$ | $1.37277\pm.05565$ | $1.37437\pm.06360$ | $1.38193\pm.05434$ | 1.37224 |
| Reversed XY, mixed | $.56466\pm.05935$ | $.64983\pm.05565$ | $.64878\pm.06360$ | $.63741\pm.05434$ | .65306 |

Shuffling the entire pilot block relative to activation gives $.00171\pm.06360$ on the ticketed reversed XY test. For the ideal geometric comparison, multiply each ticketed entry by $\widehat\lambda/\lambda$. The clock interval bounds this multiplier between .9988 and 1.0012, in addition to the tabulated counting widths.

**Changing the receiver instead.** Use the [separate polar counts](local.json) with the source at rest and the held receiver $x=(4,-4,0)/9$. Here $q=1/2+\hat s_x(u-1/2)$ is the observed polar frequency, where $u=p^4/(p^4+(1-p)^4)$ and $p$ is the active fraction among accepted offers. Undo its actual clock gate, invert the exit probability and compare the two intervention fractions. The resulting $4(18/d^2)(p_+-p_-)$ estimates $h(x)/s_x$ in the ideal lapse calibration. Multiply by $42/[1-6(x\cdot u_0)^2]$ using the separate sharp sign direction $u_0=(3/5,4/5,0)$. This predicts the rest comparison from the displaced receiver as $.99964\pm.03970$ for sharp and $-.00147\pm.03970$ for mixed. The direction is an input to this angular extrapolation. The centre uses just the multiplier 42. The exit-law inversion recovers the linear response from finite interventions without equating a finite logarithmic secant to a derivative.

**Widths.** The replay marginalizes private stations before drawing public reports. There are $n=\lceil2^{39}/d^2\rceil$ virtual offers per paired trial. For gate mass $m$, the paired difference in active labels is bounded by one with second moment at most $p_*^2m$, where $p_*=\min(1,d(\gamma+\sqrt{\gamma^2-1}))$. Thus before normalization use $(18/d^2)[p_*\sqrt{52m/n}+104/(3n)]$ by Bernstein. Invert polar frequencies monotonically at their Hoeffding endpoints $\pm\sqrt{13/n_{\rm exit}}$. The saved probes have $2^{35}$ surveys per sign of intervention. The new central polar draws use $2^{42}$ virtual exits per sign with absorption probabilities computed on the seven transient counts including holds. The 15 entropy, 12 polar-frequency and two renewal bounds together have exception at most $58e^{-26}$ conditional on the specified simulation. No extra realized radiation, elapsed time or physical ruler follows from the copy counts.

## Which radii can share a nested disclosure?

One common ticket gives nested triple reports while $192K_{\rm local}$ rises to one, up to $R\simeq.846661$. This covers the entire common-static-patch bound $R<7/9$ for the eleven filters. The triple maximum fails on approximately $(.846661,.932052)$, including $7/8$. The ideal gain peaks at $R=2/\sqrt5$.

**Four sharp questions suffice for all concentric gains.** Use one axis for four answers. Admitting every nonconstant list gives
$$
 e_4(v)=7/8-z/4-\sum_i v_i^4/24,\qquad
 G_4=\mathbb E[c e_4]=174647593/31605129216>K_{\max}.
$$
Set $K=K_{\rm local}(R)$. Before the peak take retentions $(K/G_4,0)$ on nonconstant and constant lists. After the peak take
$$
 \left(1-(1-K_{\max}/G_4)K/K_{\max},\ 1-K/K_{\max}\right).
$$
Both probabilities are nondecreasing through the join. Their difference gives precisely $K/G_4$ and both end at one. Use a shared ticket and the same list at every radius. This proves nesting for the scalar response, with the ticket retained privately for repeat comparisons. For finitely many apertures H may receive the index of first disclosure on successes. That index permits reconstruction of all smaller cuts and leaves the entropy-slope identity unchanged, since the index distribution is fixed across interventions and the two conditional active probabilities are complementary in each index class. Exact support still fails by [full rank of the hidden pilots](PILOT_ENTROPY.md). The rule need not reproduce the geometric mass or a family of translated apertures.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor
.venv/bin/python -B -Werror -m "$m.local_entropy"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_local_entropy"
~~~

# A radial sample from eight homes

[Plan](PLAN.md) · [Contacts](path.py) · [Sampling](shells.py) · [Counts and settings](receipt.json) · [Checks](test_shells.py)

**2a.** A marked BD exchange can be followed on the same neutral by three angular analyses on matched copies. Four pairs of homes and fair local choices suffice. The controller never draws a radius. At 64 rounds the observed mean squared radius is **0.600119**, compared with 0.6000000000154 from the finite law. Leaving out the local phases gives 0.563117. Losing the ability to replay them gives a nearly central distribution.

**2b.** In the limit of longer words the recorded means fill the unit ball uniformly in Cartesian coordinates. This supplies the sampling measure previously [put in by hand](../skystress/README.md#the-radial-test-without-an-entropy-fit). There is a limitation. **Any earlier tag of the same mean gives the same limiting radial integral** under this procedure. Inferring physical localization of BD action requires an additional comparison.

**Follow-up measurements.** [The same delivered neutral](DELIVERY.md) carries a late action reading and angular signs. A [separate load](LOAD.md) resolves action transfer. The [three-level code](ECHO.md) realizes a modular step with the same exposure on every completed word, while the [phase check](CLOCK.md) and [frame test](FRAMES.md) constrain the physical interpretation.

**A controlled redistribution.** [Three routes](RADII.md) match the cost and all visit counts for the diagonal inputs. A [fixed public register](SPLIT.md) uses the local clock calibration to distinguish two of them at unchanged total incidence. [The experiment](REDISTRIBUTION.md) records .12647 nats per unit transfer against .12665 predicted. Pooling the clocks erases it. [Two radial intervals](CUTS.md) would independently test the geometry with two known shells.

## Which records are compared?

Use [Holographic World, fork 204](../sky/METRIC.md), the reciprocal seam law, job `20261216-v5-r13952-02`, seed 2026120202, Level 202 shot 0. [Manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The checked [111-home extract](../returns/sites.json) has SHA-256 `1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`. The seven opening views identify the original six homes. The extra addresses and fields are checked by [reciprocal records](../ports/channel.py). The archive gives a D outcome. All repetitions are simulated follow-ups using the [release law](../../../../../SPEC.md#release-and-detection).

Add 1600534000 to each suffix. The eight seats in order are D,B,A,C,X,Z,U,T = 782,777,730,731,728,776,729,550. The first six match the angular path, where X,Z were called H,J. Here H,Y,V = 556,559,545. Each read is ordered by local writes. Round numbers give no elapsed time.

1. Before moving H, let H and Y make a fair recorded comparison by one neutral turn with a vacancy. Restore H by two turns if necessary. Record 11 bits per round and replay the same list on fresh copies for all analyzers.
2. Clear U,T by checked transfers HY, TH, UT, HV, TH. Each takes two visits and a sharp check. All nine positive-charge label assignments agree. Failure leaves the current initial placement and flux unchanged and permits a retry. First-pass success is 0.9995831155. Links DB, BA, AC, CX, XZ, CU, UT have oriented fields $0,0,0,0,1,0,-1$. Their electric term is a common $2/108$ per isolated turn on this sector.
3. At $\Pr(BD)=p$ read the primary endpoint. If B or D, apply one DB visit and record whether the endpoint changed. Otherwise score zero. The hit probability is $h=p/2$ by exponentiating that contact. Reweight the two arm alternatives to $p=1/4,3/4$ on fresh preparations. This varies incidence by design. The reference price per activated BD arm is the [separately calibrated action](../skystress/README.md) $k=\pi/4$. This step gives no energy per second.
4. Route the sharp endpoint to C by full exchanges. The two empty-helper checks in `prepare` give the negative X launch with probability $1/2$. On failure restore C from the sharp result and repeat. All eight initial seats give the same prepared ray. Given a word the early hit and final sign are independent, justifying separate count draws. The reset prevents inferring transport of the original energy from later signs.
5. Group terminal positions 4 versus 4 after each analyzer. Independently one can choose a low-bit value uniformly, keep the first seat in each corresponding pair and ask the other six to report empty. Full swaps take the two survivors to AC for [DB analysis](../sky/sky.py). Its two unnormalized effects are exactly one quarter of the grouped effects. This alternative costs an extra herald. The main draws use the grouped effects.

For $2^{16}$ words, $2^{20}$ completed trials per analyzer, six lengths and one no-phase control, 67,108,864 final Z trials also carry the BD check. The activation totals are 4,192,310 and 12,579,559 out of 33,554,432 each. `costs` gives aggregate negative-binomial preparation misses and the shared word budget. One-shot preparation would retain only 0.499792 of primaries. These are direct count draws from compiled probabilities, equivalent to each preparation and its repetitions. No trillion-event Level 202 archive was generated.

## Why these choices determine the radius law

Use the four normalized pair differences $d_j=(e_{2j}-e_{2j+1})/\sqrt2$. Two visits give a swap. Transport along the tree and undo the transport to visit any desired pair. Applying the visit separately to like members of two pairs implements $U_{ij}=[(1-i)I+(1+i)S_{ij}]/2$ on the four logical amplitudes, with $S_{ij}$ the swap. A visit inside pair $j$ multiplies just $d_j$ by $-i$. The circuit checks these identities on the entire code. Three fair bits select one of six moves or two waits. The next eight select four independent uniform fourth roots applied after the move. The all-idle word has positive probability.

**Limit.** The unphased turns contain the consecutive triple generators of [the sum-zero proof](../sky/directions.md). Their closure contains $SU(3)$ fixing the uniform vector. Conjugating by a phase on one coordinate gives another copy fixing a nonparallel vector. The two complex hyperplanes have a common unit vector $v$ and span $\mathbb C^4$. Their Lie algebras contain both skew-Hermitian couplings of $v$ to vectors in their respective planes orthogonal to $v$. By linearity they give both couplings to every vector of $v^\perp$. Commutators give all remaining pairs and diagonal differences, hence $\mathfrak{su}(4)$.

On polynomials in amplitudes and conjugates of bounded degree restricted to the unit sphere, one-round expectation is an average of unitaries for uniform measure. Equality of norms for an eigenvector of unit-modulus eigenvalue requires all terms to agree. The idle term fixes the eigenvalue to one. Transitivity makes that eigenvector constant. A contraction has no growing Jordan block there. Polynomial approximation gives weak convergence to uniform measure from every entrance. At finite depth there are only finitely many settings. This gives no total-variation convergence.

Read the four amplitudes as two high-bit rows of length two. Their population difference is $u_z$ and twice their complex overlap gives $u_x+i u_y$. Rotating the rows proves rotational invariance of $u$. Normalize four independent standard complex Gaussians. Their squared magnitudes before normalization are independent exponentials, so $(1+u_z)/2$ has law $\mathrm{Beta}(2,2)$. The resulting density $3(1-z^2)/4$ is the projection of a uniform solid three-ball. Matching all linear projections determines the joint law. Hence $\Pr(|u|\le r)=r^3$. This is the two-by-two case of [induced measures](https://arxiv.org/abs/quant-ph/0012101). The finite implementation and observation rule are specific to this experiment.

**Finite test, including correlated entrance.** Put $p_j=|v_j|^2$, $Z=\sum_j p_j^2$, $F=p_0p_3+p_1p_2$ and $D=F-(1-Z)/6$. Average over fresh initial fourth-root phases, immaterial at the pole. For pair $i,j$ the two new populations have mean $(p_i+p_j)/2$ and opposite fluctuations of variance $p_i p_j/2$. Sum the six cases and two waits, then average the final phases in $|u|^2=1-4|v_0v_3-v_1v_2|^2$. This gives
$$
 E[Z']=11Z/16+1/8,\quad E[F']=F/2-Z/32+1/16,\quad E[D']=D/2,\quad
 E[r'^2]=1-4E[F'] .
$$
The phase averages apply at each step conditional on the populations. For any integrable earlier score $J$ independent of the fresh choices, even with an entrance correlated with $J$,
$$
 E[Jr_n^2]-\tfrac35 E[J]=
 \tfrac23(11/16)^n E[J(Z_0-2/5)]-4\,2^{-n} E[J D_0].
$$
From a pole this gives $E[r_n^2]=3/5+(2/5)(11/16)^n$. With $M$ signs per axis the squared empirical radius has conditional upward bias $(3-r^2)/M$. For any bounded continuous score of $u$, conditioning on the entrance and dominated convergence give the analogous factorization in the limit. One cannot conclude spatial stress from a tag that can be freely replaced before these choices.

**Two controls.** If phases are independently renewed on every repetition without their records, averaging kills coherences and each selected pair averages its populations. Now $E[Z']=Z-(4Z-1)/16$. From the pole, symmetry among the other three seats gives $E[|u|^2]=(4E[Z]-1)/3=(3/4)^n$ for the unobserved-phase ensemble, with X,Y zero. A sharp intermediate position measurement of the logical label also destroys the relative phases. If local phases are instead omitted, the uniform component is fixed. In the two local Hadamard bases the limit is $(1/2,b,c,d)$ with the last three coordinates uniform on the complex sphere of squared radius $3/4$. For $D_*=|d/2-bc|^2$, their uniform simplex of normalized populations gives $E[D_*]=7/64$ and $E[D_*^2]=21/1280$, hence $E[r^2]=9/16$, $E[r^4]=31/80$.

## The finite-radius comparison

Freeze the [reference static geometry](../sky/STATIONARITY.md) and the clock. The lapse times proper volume gives $N\,dV=a^3d^3u$, $N(r)=\sqrt{1-r^2}$. Compare the early action slope in units of $k$ using $J=4(\widehat h_{3/4}-\widehat h_{1/4})$ with 512 primaries at each setting for each word. Its mean is one. For cut $R$ multiply $J$ by $f_R(r)=[1-N(R)/N(r)]/R$ for $0\le r<R$, zero outside. This is the diamond weighting divided by $aN$. With $\chi=\arcsin R$ the limiting prediction is
$$
 \int_0^R 3r^2 f_R(r)\,dr
 =R^2-\tfrac32\cot\chi(\chi-R\cos\chi)=\Phi(R).
$$
This calculation keeps the geometry for the weight fixed when estimating the reference-subtracted activation derivative. It does not move a material shell with the preparation fraction.

| Aperture | Limit | 64 rounds | Sample SE | Omit local phases | Lose phase records |
|---|---:|---:|---:|---:|---:|
| .4 | .005645 | .005793 | .000103 | .006923 | .208678 |
| .59375 | .031457 | .031382 | .000289 | .038895 | .328958 |
| .75 | .096869 | .096722 | .000545 | .115619 | .451343 |
| .875 | .232956 | .233047 | .000820 | .261565 | .589478 |
| .95 | .430872 | .430956 | .000955 | .460264 | .723830 |

**Uncertainty.** Each $f_R$ lies in $[0,c]$, $c=R/(1+N(R))$. Write $m=65536$, $b=512$ and $s=\ln(20/10^{-5})$. At each of five cuts, the mean exact kernel for sampled words differs from its finite-depth expectation by at most $c\sqrt{s/(2m)}$. Conditional on words and sign counts, replacing 1 by $J$ costs at most $4c\sqrt{s/(mb)}$ by the $2mb$ independent hit indicators. Hoeffding with a union bound gives these ten statements jointly except with probability $10^{-5}$. The exact mean readout shift on the simulated words is separately available and below $0.000004$ at all cuts. The standard errors in the table are descriptive. These bounds do not bound the systematic difference between 64 rounds and the asymptotic law for every kernel. The exact finite recurrence above provides an independent check for the second moment.

A different preparation or controller may give another measure. This experiment replaces one supplied quadrature by a law for recorded contact choices. What remains is to show that a **local** action measured in the cell selected by a word has this density and the same time unit as the [tilted surveys](../scopes/README.md).

From the RER root run

```sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.scatter.shells
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/scatter
```

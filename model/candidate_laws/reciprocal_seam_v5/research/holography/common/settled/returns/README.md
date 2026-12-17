# A ball weight from a single source history

**2a · Exact result.** At fork 204 in the Level 202 v5 run, a specified record of a single neutral release and two independent survey clocks gives the flat ball weight. The same written history works for every subinterval of the guide. Moving a cut of fixed radius by one contact reverses the sign of its entropy response across the centre. This is a transfer from one arm to another, with no increase in the total neutral stock.

**2b · Conditional implication.** We derive the integrated linearized Einstein constraint on a time-symmetric ball if the record split is the physical regional split, the measured pulse is the source in proper units and the unresolved bits carry independently calibrated proper area at fixed volume. [Three simultaneous counterexamples and a distinguishing measurement](AREA.md) show exactly what the radial records leave free.

[Plan](PLAN.md) · [Local archive](sites.json) · [Survey](survey.py) · [Counts](survey.json) · [One source](prefix.py) · [Results](prefix.json) · [Lean verification](Response.lean) · [Independent replay](test_returns.py)

## Receivers and preparation

Use job `20261216-v5-r13952-02`, Level 202 shot 0, [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [archive reader](../../../../../openwave/world/lens_archive.py) extracts the radius-eight neighbourhoods of local 3384777 and 3384782. The union has 111 homes. `survey.read` checks the digest, the join, the [earlier five-home receipt](../residence/README.md) and reciprocal appointments. Add 1600534000 to these names.

| Line | Twelve successive homes |
|---|---|
| Source | 558, 559, 556, 550, 729, **731, 730, 777, 782**, 783, 780, 774 |
| Parallel ruler | 582, 583, 580, 568, 756, 759, 757, 765, 762, 763, 760, 676 |

The bold homes are C, A, B, D. Contact midpoints are numbered 0 through 10. AC is 5, AB is 6 and BD is 7. Each of the [seven receivers](../relay/README.md#records-before-the-experiment) records a version increment of one at every step along either line. The first-delivery triangle bound thus saturates the enrolled walk for every pair on a line, including any shortcut outside the sample. The offset between lines is $(0,0,0,0,4,4,4)$ in the seven journals. The two lines have equal increments and constant separation vectors in all 28 placements. This establishes matched contact rulers. A proper spacetime interpretation still needs a calibration.

The following sharp releases are **prepared follow-ups**. They are reproducible from the registered operations. The archive has one primary history. Select the recorded strict EA opening and the blank electric outcome. Use $X=1$ when BD received the neutral single, $X=0$ for AC. The four terminal positions are equiprobable given the guard. The archive selects D. On fresh trials vary $x=\Pr(X=1)$ by reweighting only the side, keeping the terminal split fair. This changes neither the incoming electric readings nor the visiting list. It does not demonstrate spontaneous mass injection.

## How to read the weight

First make independent surveys on **two copies of the parallel ruler**, one launched at $k=5$ and one at $k=7$. Put a neutral 4 on one end with vacancies elsewhere, blank fields and isolated guide contacts in registered order. Start immediately before that contact or guard on arrival there. In the ordinary order the right endpoint works at 5 and either endpoint at 7 on the parallel guide. Do not count a missed launch as a monitored visit. At each active contact record the outgoing occupied end. The other end is determined. A blank neutral exchange sends either incoming end to either outgoing end with probability $1/2$. The next active comparison is the adjacent contact on that side. The intervening vacancy operations are idle.

On cut $(a,b)$ stop at the first encounter with either end contact. Count $N$ right departures **at the launching contact**, including the first opportunity. Set $N=0$ for starts outside the open cut. Every subcut uses the same two trajectories up to first exit. These are local questions and matched boundary reports. A scheduler rank never enters an elapsed time.

Let $u=k-a>0,v=b-k>0$. For a fair walk the chance to reach a specified end before the other is affine in the initial position, by the midpoint recursion with prescribed boundary values. Thus a right departure returns before absorption with probability $(v-1)/v$ and a left one with $(u-1)/u$. Absorption has a geometric tail by the positive probability of a straight exit in each block of $b-a$ steps. Conditioning on the first departure gives
$$
 n=\mathbb E N=\tfrac12[1+(v-1)n/v]+\tfrac12(u-1)n/u
 =\frac{uv}{u+v}=\frac{R^2-r^2}{2R},
 \quad R=\frac{b-a}{2},\quad r=k-\frac{a+b}{2}.
$$
The last weight is in contact units on a diameter. The calculation fixes the convention of counting right departures. Counting both gives twice this answer. [Other cuts and a coherent control](../walk/README.md) expose the role of the intermediate observations.

* Exact rational inversion verifies all 55 cuts × 11 possible launches, including zeros.
* Independent exponentiation of the full twelve-home sector on **both** lines with the incoming end retained checks $2\times 165\times 2=660$ interior cases to absolute error below $10^{-13}$. These are computation checks, not 660 archived releases.
* [Ten repeat surveys](survey.json) use 131,072 trials each. The variance per trial is $n+2n^2(v-1)/v-n^2$ by conditioning on the first step. At $(3,9)$ the two means are 1.33862 and 1.33135 against $4/3$, with standard errors 0.00412 and 0.00319.

## One monitored source for all cuts

The original plan used fresh source copies at successive returns. One source history suffices. After the primary endpoint, continue on isolated disjoint AC and BD pairs and record a sharp position at every active comparison. The occupied pair supplies exactly one independent fair bit per exposure conditional on all preceding outcomes. The empty pair writes a deterministic answer. At fixed survey tapes set $M=\max(1,N_L(0,10),N_R(0,10))$. Record $M$ bits in all, counting the primary position first. This is finite almost surely, with a finite mean. The two ruler trials can be completed first.

For each cut disclose the arm flag even if its count is zero, followed by the first $N_X$ bits of that arm. There are $2^{M-N_X}$ possible completions. The observer's entropy is conditioned on the two survey histories, **without** conditioning on the arm. Put $l=\mathbb E N_L$, $r=\mathbb E N_R$ and let $h_2(x)$ denote binary entropy in nats. Counting the equiprobable suffixes gives
$$
 S=h_2(x)+[(1-x)l+xr]\ln2,\qquad
 C=[\mathbb E M-(1-x)l-xr]\ln2,
$$
$$
 S+C=(1+\mathbb E M)\ln2-D_{\rm KL}(\mathrm{Bern}(x)\Vert\mathrm{Bern}(1/2)).
$$
Thus $\partial_x S|_{1/2}=(r-l)\ln2=-\partial_x C$. The full archive of the trial has zero slope at this reference. Its disclosed portion carries the nonzero slope. [Enumeration](prefix.py) checks 108 finite cases, including two empty prefixes. The proof covers all finite lengths.

| Cut | AC weight | BD weight | Entropy slope per unit $x$ | Predicted area change per unit $x$ divided by $b$ |
|---|---:|---:|---:|---:|
| 2–8 | 3/2 | 5/6 | $-2\ln2/3$ | $+2/3$ |
| 3–9 | 4/3 | 4/3 | $0$ | $0$ |
| 4–10 | 5/6 | 3/2 | $+2\ln2/3$ | $-2/3$ |

**Controls.** Reusing a single frozen endpoint makes only the first disclosure informative. Its probability is $u/(u+1)$, from conditioning on repeated left departures at the launch. This gives a false central slope $2\ln2/15$. Omitting the sharp intermediate questions changes the later transfer probabilities. Swapping the disclosure rules after the run reverses both nonzero slopes on exactly the same full records. A physical assignment of records to regions must therefore select the disclosure rule independently. The [primary register](../firstlaw/README.md) and the [charged pilot's action](../../../../../openwave/world/fork_diameter.md) are different observables.

## The finite-radius constraint

**Geometric identity.** Use a time-symmetric background slice of spatial sectional curvature $H^2$ with geodesic ball radius $R$ before the static horizon, or take the flat limit. Write $s$ for proper distance from the centre and
$$
 W=\frac{\cos(Hs)-\cos(HR)}{H\sin(HR)},\qquad c_R=H\cot(HR).
$$
At $H=0$ take $W=(R^2-s^2)/(2R)$ and $c_R=1/R$. On the rim $W=0$ and $\partial_\nu W=-1$. The radial metric is $ds^2+(\sin(Hs)/H)^2d\Omega^2$. Differentiating gives $\nabla^2 W=-(H^2W+c_R)g$ as a Hessian. For a perturbation $m=\delta g$ of the spatial metric,
$$
 D\mathcal R[m]=\nabla_i\nabla_j m^{ij}-\Delta\operatorname{tr}m-2H^2\operatorname{tr}m.
$$
Integrate twice. The interior adjoint $\nabla^2W-(\Delta W)g-2H^2Wg$ is $2c_R g$. The surviving boundary integrand is $m_{\nu\nu}-\operatorname{tr}m$. Consequently
$$
 \int_B W\,\delta\mathcal R\,dV=4c_R\delta V-2\delta A .
$$
Normal displacement of the rim gives zero in this combination since its mean curvature is $2c_R$. Write $\delta A|_V=\delta A-2c_R\delta V$. The Gauss identity gives $2G(n,n)=\mathcal R+(\operatorname{tr}K)^2-|K|^2$ for the unit timelike normal $n$. Extrinsic curvature $K$ vanishes in the background. Varying the normal along with the metric gives
$$
 \boxed{-\delta A|_V=\int_B W\,\delta[G(n,n)]\,dV}.
$$
Use background measure and weight. At fixed $\Lambda$ on the de Sitter reference this is the corresponding contraction of $\delta(G+\Lambda g_{\rm spacetime})$. This is a first-order geometric identity for smooth perturbations at **finite radius**. It assumes neither an Einstein source equation nor uniform density in a small ball. [Numerical sign checks](test_returns.py) vary a warped radial scale on flat and curved balls. The geometry is proved here on paper.

**Physical premises on the same comparison.** Use $c=\hbar=1$. Take the flat diameter first. Write $d$ for proper spacing between contact midpoints and $\tau$ for one calibrated pulse duration. Use derivatives per unit transfer at $x=1/2$.

1. The selected records give the actual regional entropy variation, or the omitted conditional terms have zero slope. The exterior count must refer to this same cut. If $A(n+1)-A(n)=b$ for one more unresolved bit at matched volume for every accessible suffix length $n$, with unchanged coverage and a common baseline, induction gives $A(n)=A(0)+bn$. Averaging gives $\partial_x A|_V=b(l-r)$. At the Einstein normalization $b=4G\ln2$. This is a test of independent area or equivalent transverse measurements, not a definition of the area reader.
2. The [phase experiment](../stress/README.md) distinguishes the offset of the occupied exchange under the principal-branch convention. Use that same generator here. The two opposite pulse variations are $\pm\pi/(4\tau)$. If they are the full normal energy variation located at the corresponding midpoints, then $\int W\,\partial_x T_{nn}\,dV=d(r-l)\pi/(4\tau)$. This support rule can be replaced by a measured equality of weighted moments. A finite support model needs a justified quadrature or a controlled limit of smooth sources.
3. The independent contact calibration required for this particular right-departure convention is $\pi^2d=2\ln2\,\tau$. It follows by equating $\partial_x S$ with $2\pi$ times the weighted pulse variation for one nonzero contrast. A fit using that equality would be circular as evidence. Counting both exits would double the required $d/\tau$. The [weighted local clock](../meanexit/README.md) realizes the curved kernel given an independently calibrated $H$ and proper diameter. [A common random threshold](CURVED.md) realizes the weighting by an integer count of disclosed positions. Its use as the actual regional record remains a hypothesis.

Under these premises the observers' reconstructed geometry must obey
$$
 \int_B W\,\delta[G(n,n)]\,dV
   =8\pi G\int_B W\,\delta T_{nn}\,dV .
$$
This is the linearized normal constraint on the tested ball. For a residual known to live only on a finite grid, a cut containing a single interior grid point with positive weight isolates that coefficient. Three translated measurements cannot recover an unrestricted field. For the full Einstein tensor one needs the same calibrated source and geometry in sufficiently many independent timelike directions, and control of localization and errors as in the [OPH tensor theorem](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean). A single normal constraint does not establish nonlinear evolution, the value of $\Lambda$ or acceleration.

**Scope of verification.** [Response.lean](Response.lean) proves the recursion solution, change of variables, both entropy slopes, additivity consequence, conditional normalization and one-point inference. Its `tiles`, `speed`, `energy` and `metric` hypotheses are visible in `finite_constraint`. The [area comparison](AREA.md) exhibits the remaining freedom. [Replay instructions](../README.md#replay) include the full-sector and warped-metric tests.

The geometric argument specializes the causal-diamond comparisons in [Jacobson and Visser](https://arxiv.org/abs/1812.01596). The fixed-volume question follows [Jacobson's entanglement equilibrium proposal](https://arxiv.org/abs/1505.04753). The use of translated balls is also motivated by [Faulkner and collaborators' AdS argument](https://arxiv.org/abs/1312.7856). Those results do not assign a proper area to a v5 record or select a v5 regional algebra.

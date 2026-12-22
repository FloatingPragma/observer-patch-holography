# 1 and 2a · How many levels do the recorded repairs need?

**A sufficient finite budget for the six archived preparations is 16 qubits per corner oscillator, 22 bits per field report and a reset flag per gate.** Conditional on each of their load and allocation histories, the trace norm error for the entire binned field journal is below $2^{-32}$. This includes the flags. A separate conservative budget of 32 qubits and 30 bits per report works for **every** allocation history on the four enrolled geometries up to the first minimum or 256 active commits, whichever comes first. At the cap a still-active history reports timeout. These are sufficient bounds on ideal finite instruments. The large gates were not run.

A smaller instrument was run. At one qubit per corner **all 64 trials reset**, and the observed first-pass rate response was $0.182\pm0.037$ against 0.999 expected from the similarly binned ideal meter. Every trial counted.

[Integer bounds](bound.py) · [Full 20-home simulation](small.py) · [Finite records](two_levels.npz) · [Certificates and controls](results.json) · [Tests](test_capacity.py) · [Ideal instrument](../FIELD.md)

## The comparison at home 0

Use the first through last active commits on each [received history](../records/). Retain the signed lower-home gain $J$ on every seam. Let $Y=(lo+hi)/2$ and $D=\sqrt{s}(lo-hi)/2$, together with the rate $P$ and closing comparison $Z$. The independent standard Gaussian $D$ has its own sign boundary at zero. That sign determines allocation when needed. Its magnitude remains half-normal conditional on all signs. The rest of the ideal instrument is Gaussian conditional on the discrete history, averaging over the pointer answers. The results concern that distribution. They give no error conditional on specific real-valued pointer answers.

Use the [integrated local instruments](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/CUTOFF.md#what-is-finite) with the Unison settings. Keep $d$ Fock levels, starting from the normalized thermal truncation. In increasing edge order apply the combined opening comparisons, then the separate nonzero signed displacements. Apply all rates in corner order, then closing comparisons in edge order. Each quantum gate projects its operated outputs onto the kept levels. On failure retain the bin, flag and replace those local outputs by the ground block. Continue. The ordering matters after truncation. The exact split sign is independent of the finite quantum output, so the same load path and first minimum can be used under both laws. The load controls, hand and receipt routing are unchanged. Deterministic copies and digests of the **binned** payload preserve the bound.

Use bins of width $2^{-12}$ on $[-R,R)$ plus two tails, with distinct outcome labels. Saturate their numerical representatives to the outermost centres. Check the sign directly in the split bin. On the archived floating point answers all reconstructed splits agree and there are zero tails at the radii below. Rounding lo and hi separately creates 20 ties across the six histories. These checks examine saved ideal readings. Reset probabilities in the table come from the finite instrument bound.

| Seed | Homes | Active commits | Qubits per oscillator | R | Upper bound on any reset or tail |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1801 | 20 | 6 | 13 | 128 | 7.39 × 10⁻¹⁷ |
| 1802 | 80 | 61 | 15 | 256 | 1.40 × 10⁻¹⁸ |
| 1803 | 320 | 65 | 15 | 128 | 1.35 × 10⁻²¹ |
| 1804 | 1,280 | 220 | 16 | 256 | 4.85 × 10⁻²¹ |
| 2804 | 1,280 | 98 | 15 | 256 | 1.11 × 10⁻¹⁸ |
| 3804 | 1,280 | 167 | 15 | 256 | 6.31 × 10⁻¹¹ |

The 1804 path uses 999,070 quantum gates, 1,408,440 field reports and 31,984,750 bits for one copy of their bins and flags. The uniform 1,280-home budget uses at most 50,806,273 bits for these items and a timeout bit. These counts exclude load entries, routing, duplicated copies, arithmetic, gate implementation workspace and the separate two-level hand. No estimate here bounds the probability of a timeout over random load paths. Both laws use the same cap and mark every excess duration. None of the six histories timed out. There is no fixed budget for unbounded durations or refinement.

## Why the bound is small enough to compute

Write $r_i$ for corner degree, $A_i=r_i/6$, $B$ for the difference on $x_i/\sqrt{A_i}$ and $K=B^TB$. The triangle identity $\sum_{i<j}(u_i-u_j)^2\le3\sum u_i^2$ on each face gives $K\le9I$ by double counting. The diagonal of K is six. Put $v=3/2$, $h=1/3$, $a=v+sT$ for a pass bound T. The following estimates use the **ideal** state after forgetting pointer answers, given the signs and gains.

### Marginal variances

For an eigenvalue $k>0$, write $\omega^2=k(1-k/36)$. Each whole pass rotates $(\omega x,p)$ up to displacements and additive noises. The first and last momentum recoils contribute covariance traces $sk/4$ each. The position recoil, followed by the last shear, contributes $(s/2)(\omega^2+k^2/36)=sk/2$. The initial covariance in these variables is bounded by $v(1+k)I$. Independence and rotation therefore bound the covariance after any complete pass by $(v+ak)I$. This includes input averaging, all modes and all recorded thermal noise.

Let $L_*$ be the largest area-weighted mean graph distance from any corner to all corners. On the mean-zero subspace, Jensen's inequality on $u_i=\sum_j A_j(u_i-u_j)/\sum_j A_j$ and Cauchy–Schwarz along shortest paths give $x_i^2\le L_*\|Bx\|^2$. Thus the diagonal of $K^+$ is at most $L_*$. The common mode has zero kick and momentum noise and freely drifts with position recoil. It contributes at most $[v(1+T^2/9)+sT/2]/\sum_i A_i$ to any position variance.

These observations give the following bounds on any one corner, including partially completed layers.

$$
V_x=2L_*+4a/3+\frac{v(1+T^2/9)+sT/2}{\sum_i A_i},
\qquad
V_p=v+6a+\tfrac29(v+9a)+3s/2.
$$

Indeed $1/\omega^2\le4/(3k)$. The difference covariance has operator norm at most $4(v+9a)/3$. In a partial first layer, momentum at one corner is its entering value minus a sum of differences with squared coefficient norm at most $6/36$, plus independent recoil of variance at most $6s/4$. The two deterministic terms use the same block-diagonal covariance **upper bound** in normalized variables, so their bounds add even if the actual covariance has cross terms. In a partial final layer, start at the completed endpoint and undo the remaining deterministic shear. This gives the intermediate momentum plus the remaining independent recoil. Dropping that recoil only decreases the variance. During a rate layer each position is either its entering or its eventual value. The report variance bound is therefore

$$
V_R=\max\{1, V_p+1/(2s), 4(v+9a)/3+1/s\}.
$$

### Displacement and duration

[The integer replay](bound.py) works with the means $u_i=x_i/\sqrt{A_i}$, $w_i=p_i/\sqrt{A_i}$, initially zero. Each half edge changes $w_i$ by $-(u_i-u_j)/r_i$ and its partner with reversed orientation. The load kick adds $6J/r_i$ with the corresponding sign, and drift adds $w_i/3$ to $u_i$. Track all intermediate maxima with a common denominator multiplied by 30 at each half layer and three at each drift. The ceilings $m_x,m_p$ bound the original means as well. Only the archived integer gains enter this calculation.

For a uniform alternative let E be the number of edges. Every completed gain impulse contributes at most $\sqrt{4/3}\sqrt E$ to the position vector norm and $3\sqrt E$ to the momentum norm at later endpoints. This follows from the sine and cosine transfer and $\|\omega^{-1} B^T\|\le\sqrt{4/3}$ on positive modes. The kick commutes with the opening shear. A partial shear at a corner costs at most $\sqrt6\,\|Bx\|/6$, and a partial kick at most $3\sqrt E$. Consequently $m_x=\lceil2T\sqrt E\rceil$ and $m_p=\lceil5(T+1)\sqrt E\rceil$ suffice, including $x_i/\sqrt{A_i}$. Use $T=256$ for the uniform comparison. No future loads are required to set that budget.

### Photon cutoff and journal error

A heterodyne comparison is used here solely as a mathematical bound. For any one-mode state, integrating the coherent-state density over angle eliminates the off-diagonal number entries. Given number $j$, the squared radius $(q^2+p^2)/2$ then has density $e^{-u}u^j/j!$. For $j\ge d$ the probability of exceeding $d/2$ is at least one half, since it equals the probability that a Poisson variable of mean $d/2$ is at most $j$. Markov's inequality gives the bound. Therefore the number tail is at most twice the heterodyne tail.

The ideal Gaussian heterodyne distribution is the quadrature Gaussian convolved with the vacuum, adding $I/2$ to its covariance. Its largest eigenvalue is bounded by $V_x+V_p+1$ by trace. The radial tail of a standard two-dimensional Gaussian at radius $r$ is $e^{-r^2/2}$. Each gate touches at most two corners. A union bound gives ideal rejection probability at most

$$
4\exp\left[-\frac{(\sqrt d-\sqrt{m_x^2+m_p^2})_+^2}{2(V_x+V_p+1)}\right]=4e^{-b}.
$$

For $C$ quantum gates and n corners the trace norm difference is at most $2n2^{-d}+6Ce^{-b/2}$. Apply the [projection and telescoping argument](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/CUTOFF.md#error-on-the-actual-recorded-comparisons) to the full joint ideal prefixes with reports retained. The omitted prior mass per corner is $2^{-d}$. Ideal flags are zero. At most half this trace norm bounds any change in event probability. For M pointer values the ideal probability of any tail is bounded by

$$
2M\exp[-(R-\max(2m_x,m_p))_+^2/(2V_R)].
$$

Add this to half the trace bound for the finite reset-or-tail comparison. The code checks rational inequalities using $\log 2<7/10$, rounds radii conservatively and caps exponents at 256. This also bounds the independent absolute split magnitudes given signs. For the largest uniform budget the level dimension is $2^{32}$ per corner. The guarantee concerns exact finite completely positive maps specified by integrated matrix elements. Numerical gate synthesis at those dimensions remains untested.

## A reading and a deliberately undersized control

Let $f=B^TJ_1$ be the opening gain impulse. For each of these histories it is nonzero. Home 0 can form $f^TP_1/\|f\|^2$ from the first rate reports and gains. Its ideal mean conditional on the discrete history is one. Omitting the impulse gives zero. With $C_1=\lceil\sqrt n/\|f\|\rceil$, trace bound $\epsilon$ and ideal tail bound $2^{-64}$, the finite mean differs from one by at most

$$
C_1[2^{-13}+(\sqrt{V_R+m_p^2}+R)2^{-32}+R\epsilon].
$$

This uses the bin half-width, Cauchy–Schwarz on tails and bounded numerical bin representatives. The path certificates give less than 0.000123 in all six cases. An individual archived answer fluctuates, for example 1.02949 on seed 3804. This expectation bound gives no pathwise guarantee for a rare real-valued outcome.

[The small experiment](small.py) fixes the six active passes, all allocation signs and 22 transfers from [1801](../records/0/). It draws fresh thermal inputs truncated to levels 0 and 1 with probabilities 2/3 and 1/3. Each trial evolves all 4,096 amplitudes. It uses the [integrated two-level gate compiler](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/finite.py), with first and last strength and phase 1/6, rate strength and phase 1/3 and a separate unit displacement on every nonzero gain. Each trial retains all 612 bins and all 454 gate flags. The standardized split is drawn from the appropriate signed half-normal. No release, later probe or additional repair is involved.

The width is 1/2 with tails represented by ±8.25. All trials had 25 to 44 resets, 2,175 in total. Five bins were in tails. The first-rate score was 0.1823 with standard error 0.0373 over trials. Integrating the ideal first-rate Gaussian in those same bins gives 0.99885. Its diagonal variance is $3+1.5(K^2)_{ii}/36+K_{ii}/12$. The comparison includes all failures. The maximum quadrature-change and completeness diagnostic was $1.12\times10^{-15}$ or less. This is a numerical control with no rigorous quadrature rounding enclosure. Cached or regenerated eigenvectors can differ between numerical libraries.

Replay from the repository root. The optional acquisition command replaces only the small simulated tape.

```sh
python -m model.candidate_laws.unison.capacity
python -m pytest -q model/candidate_laws/unison/capacity
# Optional regeneration
python -m model.candidate_laws.unison.capacity.small --acquire
python -m model.candidate_laws.unison.capacity --write
```

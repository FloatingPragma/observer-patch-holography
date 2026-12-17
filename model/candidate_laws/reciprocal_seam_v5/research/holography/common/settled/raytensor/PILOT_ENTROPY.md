# Minimum copies for a positive disclosure with the pilot address hidden

[Reader](quantum.py) · [Counts and exact spectra](quantum.json) · [Tests](test_quantum.py) · [Two-copy estimation](PAIRS.md) · [Addressed aperture](APERTURE.md)

**2a · Result.** At $R=3/4$, four identical high-bit pilots are necessary and sufficient for a collective effect to give the specified entropy change for every direction. With only the available sharp X, Y and Z questions, chosen adaptively on separate copies, the minimum is nine. Six suffice and are necessary for a collective effect to match the aperture's unconditional disclosure rate as well. No finite number gives exact spatial support.

| Comparison on one offer | Minimum extra pilots | Probability of showing a label in the construction |
|---|---:|---:|
| Collective effect, signed entropy response | 4 | .30351 |
| Collective effect, full quadratic aperture moments | 6 | .14087 |
| Adaptive sharp-axis signs, signed entropy response | 9 | .45921 |

## What H records

Use the [registered v5 World fork 204](README.md), Level 202 job 20261216-v5-r13952-02, shot 0. The [opening manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 is
~~~text
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a
~~~
On each fresh offer choose $v$ privately from the [57 weighted pilots](panel.py). Use the same A,C activation intervention with gain $d$ and the same fair D or B choice. Given $v$, the extra pilots are independent of activation and each other. A fixed gate sees only those pilots and its own randomness. It has no access to the label, intervention, signal direction, route, low bit, visit count, private setting or another offer. H (1600534556) receives D, B or blank on success and **wait** on failure. Only this public journal enters the entropy. If the label was already public, the calculation concerns a new redacted journal. Neither copying an unknown specimen nor a shared elapsed time is needed. The source repeats the preparation.

Let $e(v)$ be the gate probability, $p=\mathbb E[e]$ the unconditional disclosure fraction and $r$ the active probability conditional on disclosure. The four public probabilities are $(pr/2,pr/2,p(1-r),1-p)$. The opposite intervention replaces $r$ by $1-r$ and leaves $p$ fixed. Thus the binary entropy terms in $h(p)+p[h(r)+r\ln 2]$ cancel in the difference, exactly at population frequencies. In the [registered normalization](README.md),
$$
 \frac{18}{d^2\ln 2}(S_+-S_-)
 =\mathbb E[e(v)F_b(v)],\qquad
 F_b(v)=|b|^2/6-(b\cdot v)^2 .
$$
The target is $K|b|^2$, $K=9\sqrt7/(640\pi)=.01184299873\ldots$. Estimating a signed mean and multiplying the answer by an arbitrary factor would bypass the constraint $0\le e\le1$. Here a single gate actually selects which labels are disclosed. Changing that gate with the label, pooling across offers, or granting additional side information changes the optimization problem.

## Four collective copies

Write $z=|v|^2$, $c_v=1/6-z/3$, $\rho_v=(I+v\cdot\sigma)/2$ for the high-bit preparation. An arbitrary two-outcome effect $0\le E\le I$ gives $e(v)=\operatorname{tr}(E\rho_v^{\otimes m})$. Define
$$
 A_m=\mathbb E[c_v\rho_v^{\otimes m}],\qquad B_m=\mathbb E[\rho_v^{\otimes m}].
$$
Averaging the three unit-axis targets shows that the gain cannot exceed $\operatorname{tr}(A_m)_+$, the sum of positive eigenvalues. Diagonalize and admit the positive eigenspace. Averaging the questions over proper signed permutations preserves this scalar and makes the quadratic response isotropic. These rotations kill cross terms and equalize the diagonal terms. Thus the bound is attained for all $b$ simultaneously. Unused copies can be ignored.

The symmetric prior has $\mathbb E z=1/2$ and $\mathbb E z^2=5/16$. Its odd moments vanish. Expanding three copies gives
$$
 A_3=-\frac{1}{1152}\sum_{i<j}\sigma_i\cdot\sigma_j .
$$
Here the dot denotes the sum of three products on different copies. Since $4J^2=9I+2\sum_{i<j}\sigma_i\cdot\sigma_j$, spins $3/2,1/2$ give eigenvalues $-1/384,+1/384$ with multiplicities four each. The maximum $1/96$ falls short.

For four copies take the complement of the totally symmetric space. In an eigenbasis of $\rho_v$ there is one symmetric vector per excitation number. Summing its probabilities gives admission
$$
 e_4(z)=1-\sum_{i=0}^4\lambda_+^i\lambda_-^{4-i}
        =(11-10z-z^2)/16,\quad \lambda_\pm=(1\pm\sqrt z)/2 .
$$
On the actual four orbits the gain is $292251643/21070086144=.01387045\ldots$. The exact spectrum confirms optimality. Keep a success with probability $K/\mathbb E[c_v e_4]=.85382926\ldots$. This last attenuation deliberately uses the desired calibration.

## Six collective copies for the stronger comparison

Require the [continuum aperture moments](APERTURE.md#2b--proof-of-the-cubature) on $1,z$,
$$
 (M_0,M_1)=(.1408664011\ldots,.0349042044\ldots),\qquad K=M_0/6-M_1/3 .
$$
For five copies with $\operatorname{tr}(E B_5)=M_0$, the upper bound becomes
$$
 \operatorname{tr}(E A_5)\le M_0/16+\operatorname{tr}(A_5-B_5/16)_+
 =M_0/16+10\frac{11248133}{42140172288}<.011474<K .
$$
The [reader](quantum.py) forms the integer matrix after clearing the rational prior and the pilot denominator $32^5$. Its other three eigenvalues, in units of $1/42140172288$, are $-359241259,-352207331,-38683141$ with multiplicities $2,4,16$. The comparison uses 128-bit interval arithmetic.

On six pilots the total-spin 0 and 1 probabilities are
$$
 p_0(z)=5(1-z)^3/64,\qquad p_1(z)=9(1-z)^2(3+z)/64 .
$$
Indeed the multiplicities are $\binom63-\binom62=5$ and $\binom62-\binom61=9$, obtained by subtracting neighbouring magnetic counts. Each magnetic component with $i$ up spins contributes $\lambda_+^i\lambda_-^{6-i}$. Admit spins 0 and 1 with probabilities $.51258700\ldots,.92442695\ldots$ respectively, all others with zero. These numbers solve the two linear equations $\mathbb E[e]=M_0,\ \mathbb E[ze]=M_1$ for $e=a_0 p_0+a_1p_1$. Both probabilities lie strictly inside the unit interval. Symmetry then integrates every polynomial through degree two. This calibrates the gate from the two geometric moments without a directional source fit. The collective spin measurements are supplied joint operations. The fork has no demonstrated implementation of them here.

## Nine independent sharp questions

The eight-home [exchange and phase turns](../scatter/path.py) implement quarter turns on the high bit. The reader checks by the full electric generators that all four launch words reach their complete orbits of $1,24,24,8$ settings under these turns. It then uses the same fixed high-bit questions in every orientation. Fresh terminal signs of axis $i$ have probabilities $(1\pm v_i)/2$. Only one question is asked of each copy.

For a history $h$ of six sign counts, write $\ell_h(v)$ for the product of the corresponding probabilities. At depth $m$ disclose exactly when $\mathbb E[c_v\ell_h(v)]>0$. The optimal scalar reward for any shorter history is
$$
 V(h)=\max_{i=X,Y,Z}\{V(h+i+)+V(h+i-)\},\qquad
 V(h_{\rm terminal})=\max(0,\mathbb E[c_v\ell_h(v)]) .
$$
The likelihood already includes the prefix. This recursion counts each possible next result once. Randomizing a question cannot improve a maximum. Use the first maximizing axis, with a uniform random rotation of the entire question frame before starting. The rotation ensures isotropy. Exact integer recursion gives
$$
 V_8(0)=.0112237992\ldots<K<.0124364941\ldots=V_9(0).
$$
Retain a nine-question success with probability $K/V_9(0)=.95227792\ldots$. Private repeat selection, adaptive control, fair routing, the final ticket and the H disclosure channel are supplied apparatus. The questions themselves use the tested fork operations. The bound covers adaptive X/Y/Z questions, leaving other local measurements outside its scope.

## 2a → 2b · A held comparison and the support limit

The [receipt](quantum.json) uses new simulated draws for the reversed XY filter $n=(9,4,-4,0)/7$. It marginalizes the private setting and pilot outcomes before drawing paired counts with a common gate. Both public histograms keep D, B, blank and wait separately. The following readings divide the normalized entropy difference by $K$. Shuffling uses a new independent address for the entire pilot block. Then disclosure is independent of activation and the prediction vanishes.

| Gate | Ray | Fair mixture | Shuffled ray |
|---|---:|---:|---:|
| Four collective | $1.35847\pm.03817$ | $.66166\pm.04189$ | $.00485\pm.03817$ |
| Six collective | $1.37028\pm.02601$ | $.65056\pm.02854$ | $.00570\pm.02601$ |
| Nine sharp | $1.37306\pm.04695$ | $.65161\pm.05153$ | $.00297\pm.04695$ |
| Prediction | $1.37224$ | $.65306$ | $0$ |

Each comparison uses $n=\lceil2^{35}/d^2\rceil$ virtual offers and seed 202612171431. The raw coupled active difference lies in $\{-1,0,1\}$. Its second moment is bounded by $p$ times the squared one-pass admission probability $p_*^2$ by [the paired-score bound](REGION.md). Thus the Bernstein width is $18[p_*\sqrt{52p/n}+104/(3n)]/(d^2 K)$ with family exception at most $18e^{-26}$. These are conditional counting uncertainties for the supplied probabilities.

**Support obstruction.** Every pilot has $z<1$. Hence $\rho_v^{\otimes m}\succeq(1-\sqrt z)^m I/2^m$, giving $e(v)\ge(1-\sqrt z)^m e(0)$. All three noncentral shells have $z>1/2$, so $e(0)\ge 6K/\Pr(v=0)>0$ for the required gain. Every finite rule therefore leaks to stations outside $R$, including the six-copy moment match. The result establishes a positive entropy response on this hidden-address interface. The response does not certify an aperture with sharp support, select a metric or establish a proper area change independently of the ruler calibration.

## Replay

From the repository root with python-flint and SymPy installed run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor
.venv/bin/python -B -Werror -m "$m.quantum"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_quantum"
~~~

Append --write to the first command to regenerate the receipt.

# Comparing intervals with a bounded random clock setting

**2a and 2b.** The [clock on 4720](MISSED_TURNS.md#a-sharp-prediction-for-one-randomized-comparison) can be tested using only strengths between zero and **9/314 of its free generator**. On the interval from credit 332 to 333 of release 3142, the return probability is **below one half** on every fitting free clock in that theorem. The equally spaced clock advancing just one sector gives **more than 0.9999**. The same sampling rule keeps the [two-release discrimination margin](RELATIVE_GAIN.md#a-local-transition-reading) and supplies a proposed duration comparison for [4224](PHASE_GUARD.md). The strength control and the transition measurements are additional apparatus.

[Exact checks](bounded_scan.py) · [PC-015017](../../clock/VISIBILITY.md)

## The setting and its response

On independent copies start at a fixed ray, gate a freely evolving finite clock for duration $T$ and ask if it returns to that ray. Multiply its generator during the gate by $mS$, where $m>0$ is a chosen upper limit and **$S$ is the smallest of six independent uniforms on $[0,1]$**. This scales all the energy differences by the same factor. Require that the preparation, duration, paid path and readout are unaffected by this random choice. With probabilities $p_j$ in the distinct energies and angular frequency differences $\omega_{jk}$, the predicted probability is

$$
 \sum_j p_j^2+2\sum_{j<k}p_jp_k K_6((m\omega_{jk}T)^2),
 \qquad K_n(v)=\int_0^1 n(1-s)^{n-1}\cos(s\sqrt v)\,ds.
$$

This follows by expanding the squared return amplitude. Every term with a nonzero frequency and positive weights decreases strictly with $T>0$. Only a binary return probability per strength distribution is needed. The distribution of the strength is continuous. Replacing it by finitely many settings without an upper frequency bound loses the [uniform separation](MISSED_TURNS.md#why-no-fixed-finite-menu-works-uniformly).

## A strict order and two sharp margins

$K_6(v)$ is strictly decreasing and strictly convex in $v>0$, and strictly concave as a function of $1/v$. Hence for $0<a<b<c$, $x>0$, the first drop as a fraction of the total drop satisfies

$$
 \frac{b^2-a^2}{c^2-a^2}
 <
 \frac{K_6(a^2 x^2)-K_6(b^2 x^2)}{K_6(a^2 x^2)-K_6(c^2 x^2)}
 <
 \frac{a^{-2}-b^{-2}}{a^{-2}-c^{-2}} .
$$

Use the chord inequalities in the two coordinates. The limits at zero and infinity attain the two bounds respectively, by the series and recurrence below. After cross multiplication these inequalities survive any matched mixture of active gaps with a common positive readout gain. For $a,b,c=40,41,42$ the two separate drop fractions thus exceed $81/164$ and $83\cdot1600/(164\cdot1681)$, each greater than $12/25$. The [four-setting sign test](RELATIVE_GAIN.md#a-local-transition-reading) goes through with the same margins. Multiply all four strength limits by a common positive factor if the apparatus has a lower ceiling.

**Proof.** Integrating twice by parts gives $vK_n=n(n-1)(1-K_{n-2})$ for $n\ge3$, with $K_2=2(1-\cos x)/v$ and $x=\sqrt v$. First prove $K_4''(v)>0$. For $0<v<30$, differentiate the cosine series
$$
 K_4(v)=\sum_{j\ge0}\frac{(-1)^j4!v^j}{(2j+4)!}
$$
twice. Successive absolute terms have ratio at most $v/30<1$. For $v\ge24$ use
$$
 x^8 K_4''(v)/6
 =4x^2-24+(24-x^2)\cos x+9x\sin x
 \ \ge\ 3x^2-9x>0 .
$$
By conditioning on the fifth smallest of six uniforms, $S$ is distributed as that value times an independent minimum of four uniforms. Indeed the four points below it, unordered, are uniform independent draws on the shortened interval. This makes $K_6$ a positive mixture of $K_4$ at rescaled positive arguments. Thus $K_6$ is strictly convex and, since it tends to zero, strictly decreasing. Its second derivative in the inverse coordinate equals
$$
 v^3(vK_6)''=-30v^3 K_4''<0 .
$$

The polynomial density $6(1-s)^5$ has the **lowest possible degree for the inverse concavity on all scales**. If a polynomial density $p$ has its first nonzero derivative at $s=1$ of order $j<5$, integration by parts gives a nonzero leading oscillatory term of order $x^{-j-1}$ in its cosine transform $k(x)$. Endpoint zero contributes only even inverse powers starting at $x^{-2}$. For inverse concavity one needs $x k''+3k'\le0$ since $v=x^2$. The $x^{-2}$ term cancels and all remaining nonoscillatory terms here are $O(x^{-5})$. The leading oscillatory term has order $x^{-j}$ and takes both signs arbitrarily far out. The integration-by-parts expansion terminates, so one can differentiate term by term. Thus $p$ must vanish to order at least five at one. At degree five normalization forces the stated density.

## A single setting distribution on 3142

Use the [proved minimum](MISSED_TURNS.md) of 157 period thirds on the named gap, and the equal energy weights and three distinct energies of the sharp three-sector hypothesis. With $m=9/314$, each adjacent maximum angle in increasing energy order is at least $3\pi$ and the outer angle at least $6\pi$. By monotonicity,

$$
 \Pr(\mathrm{return})\le\tfrac13+\tfrac49K_6(9\pi^2)+\tfrac29K_6(36\pi^2)<\tfrac12 .
$$

The first bound is sharp by the equally spaced 157-thirds example. Specifically
$K_6(v)=30/v-360/v^2+720(1-\cos\sqrt v)/v^3$.
At the two arguments substitute the exact cosine values $-1,1$. The resulting rational expressions decrease for $v\ge81$, so $\pi>3$ suffices. On the one-step equally spaced alternative use $\cos t\ge1-t^2/2$ and $\mathbb E S^2=1/28$. The result is at least $1-3\pi^2/(14\cdot157^2)>0.9999$. This requires the same ratio between free and scaled generator across copies.

## Unknown interferometer phase and a test on 4224

Compare the blank 4224 gates at pilots 9 to 10 and 13 to 14 using the same peak strength, nonzero transition and lower-bounded readout contrast. A smaller averaged return at the earlier step implies a longer duration. A time-independent phase between the clock levels can be removed separately in each gate by five ensemble means under the following model.

Suppose the recorded mean at phase setting $h$ and relative strength $s$ has the form
$$
 P_h(s)=a+b\cos(\phi+h+sx),\qquad x=m\omega T,\quad b\ne0.
$$
For two levels this is the squared visibility prediction $W$ for the relative unitary $\operatorname{diag}(1,e^{i(\phi+h+sx)})$ with both populations positive, allowing a further fixed affine detector conversion. The controlled phase is a **relative clock-level** phase. Changing the origin of a spatial fringe scan does not enact it. Require fixed $a,b,\phi$ only within the five means and the same $|\omega|$ across the two gates being compared.

Read $P_0,P_{\pi/2},P_\pi$ with zero strength. This gives $a=(P_0(0)+P_\pi(0))/2$. Read $P_0,P_{\pi/2}$ averaged over the bounded strength. For either set of readings put
$$
 Z=(P_0-a)+i(a-P_{\pi/2}).
$$
Then $Z_0=be^{i\phi}$ and $\operatorname{Re}(Z_{\rm avg}/Z_0)=K_6(x^2)$, where $Z_{\rm avg}$ denotes the ensemble mean. If every recorded mean errs by at most $e$, the two complex errors are at most $\sqrt5 e$ and $2\sqrt2 e$. For nonzero measured $Z_0$ the recovered real quotient errs by at most $(\sqrt5+2\sqrt2)e/|\widehat Z_0|$, since the true complex quotient has modulus at most one. Demand separated intervals for a strict ordering.

In [PC-015017](../../clock/VISIBILITY.md#records-and-test), use the reference-corrected reading only after independently bounding the residual and verifying a positive floor on the reference. For example $|Q_A-WQ_B|\le\epsilon$ and $Q_B\ge q>0$ give an error contribution at most $\epsilon/q$ on the ideal contrast ratio. Account for measurement errors and the full random-setting domain. A single contrast calibration for one evolution does not certify every strength. A fixed detector phase is distinct from a shift inside the [pilot calendar](PHASE_GUARD.md). Neither this clock gate nor the phase control is measured in the listener record. No gravitational cause is inferred.

Run **python3 -IBS bounded_scan.py** for the derivative identities, margins, probability bounds and phase controls.

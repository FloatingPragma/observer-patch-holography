# A finite two-sign receiver for every bearing up to radius .86

[Implementation](uniform.py) · [Tests](test_uniform.py) · [Discrete receivers](BLIND_GATE.md) · [Local comparison](LOCAL_ENTROPY.md)

**Result.** Six native programs with rotations and terminal bin choices give 216 signed settings. For every known receiver $|y|\le43/50$ and every hidden pilot $|v|\le1$, at most two terminal signs on independent copies at that same pilot give the exact positive acceptance
$$
 A(y,v)=\frac{3(1+y\cdot v)^2+(1-|y|^2)(1-|v|^2)}{16}.
$$
It is at least $147/40000$ pointwise. The [stationary pilot supply](panel.py) gives **$7/32$ admission at every receiver**, hence the accepted law is exactly the order-three row $Q_y$. No pilot address or fitted activation reaches the gate.

## 2a · Operations and certificate

For a supply that also preserves the hidden pilot marginal, see the [stationary receiver journal](SCREEN.md). Its weights and radius bound differ from the uniform comparison below.

Use the [registered v5 World opening](../scatter/README.md#which-records-are-compared), fork 204, Level 202 job 20261216-v5-r13952-02, seed 2026120202 shot 0. The [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. The archive fixes the opening. This is a finite calculation of follow-up probabilities. H at 1600534556 asks for sharp high-bit signs from fresh, matched eight-home pilots. Only terminal grouped positions are read. No operation count gives elapsed time.

For each of the six integer tuples in SEEDS, with sum of squares 256, compile the Hermitian involution
$$
 U=\big[(aX+bY+cZ)\otimes Z+I\otimes(dX+eY)\big]/16
$$
on the four odd coordinates. Use the [low-bit randomization and high-bit turns](BLIND_GATE.md#2a--what-the-receiver-gets). The high-bit Z comparison after $U$ has mean $u\cdot v$ where
$$
 u=(2ac,2bc,256-2a^2-2b^2)/256 .
$$
High-bit quarter turns and bin reversal give its signed permutations. The full eight-home calculation verifies all six words with the enrolled electric terms. A final sign uses at most **518 visits** after preparation. There is no intermediate filter.

**Compilation proof.** Reduce a column by left multiplication. Clear its Gaussian denominator by the least power of $1+i$. At positive exponent an even number of the numerators are odd modulo $1+i$, by the squared norm. Pair those entries. A phase $-i$ on the second if necessary makes both numerators after the turn $(a+ib,ia+b)/(1+i)$ divisible by 2 before division. The denominator exponent drops by one. An integral unit column is a phased basis vector. A full exchange and local phases set it in place. Repeat on the remaining block. The resulting word equals $U^{-1}=U$. The code checks exact dyadic reduction to the identity.

**Coverage.** The convex hull of the 216 vectors contains the ball of radius $k=122/125$. To check this, order the nonnegative coordinates of a polar vector decreasingly. Its scalar products with the six sorted absolute triples must be at most one by rearrangement. Together with the three chamber walls these are nine linear inequalities. Enumerating intersections of three walls with integer arithmetic gives maximum squared polar norm $167936/160083<1/k^2$. Thus any mean $k\,d\cdot v$ for a unit direction $d$ is available. Intersect its ray with a boundary triangle and mix those three questions and a fair independent answer. The exact certificate precedes numerical triangle lookup.

**Five possible pairs.** Put $r=|y|$, $t=r^2$, $e=y/r$ with any unit choice at zero. Let $f_1,f_2$ be perpendicular unit axes completing a frame. Define
$$
 H=\tfrac12(4-t+(2t+1)/k^2),\qquad
 m=3r/(kH),\qquad b=\frac{2(1-t)}{Hk^2(1-m^2)} .
$$
Choose one pair of directions with probability equal to the weight in the table divided by four. The unused probability rejects immediately. Ask the two questions independently, each with mean $k\,d\cdot v$. Accept exactly two positives.

| Directions | Weight for each pair |
|---|---:|
| $e,-e$ | $4-t-H$ |
| $\sigma e,\sigma e$ for $\sigma=\pm1$ | $H(1-b)(1+\sigma m)/2$ |
| $me+\sqrt{1-m^2}f_i,\ me-\sqrt{1-m^2}f_i$ for $i=1,2$ | $Hb/2$ |

For positivity put $B=(4-t)k^2+2t+1$, $C=(4-t)k^2+6t-3$. The first weight is positive since $(4-t)k^2>1+2t$. The quadratic $BC-36tk^2$ is convex, decreasing up to $(43/50)^2$, and greater than $1/100$ there. This gives $m^2<1$ and $b<1$. Expanding the five products gives constant $4-t$, linear term $6y\cdot v$, longitudinal quadratic coefficient $4t-1$ and transverse coefficients $-(1-t)$, all divided by 16. The replay checks 513 rows against the independent transition matrix, including the entire panel of hidden pilots on each row.

Exact mixing uses calibrated probabilities. With independent midpoint tickets of $j$ bits each, rounding only the branch choices changes acceptance by at most $11/2^{j+1}$ under coupling, five possible switch points for the pair choice and three per axis. This excludes preparation, direction and aperture calibration errors. The mean number of raw offers per accepted row is $32/7$, with no deterministic bound on retries.

## 2b · A common local disclosure

Supply one uniform Euclidean draw $y$ in the unit three-ball, then use the accepted law of the pilot there. Consider any finite family of geodesic balls on the calibrated hemisphere lying entirely in $|y|\le.86$. Outside the receiver domain all reports are waits. If counting a common raw stream, there use an independent acceptance of $7/32$ to preserve the uniform distribution of admitted receivers. For a ball with angular radius $a$ and sine $R\le32/257$ use the **same independent ticket** for the thresholds
$$
 16 W_B(y)=16\,[\cos d(y,c)-\cos a]_+/\sin a .
$$
They are bounded by $16\tan(a/2)\le1$. The bound excludes $R=1/8$ without a change of scale. The [inclusion inequality](../inclusion/OFFCENTRE.md#the-comparison-and-inclusion-proof) gives nesting even with moving centres. At disclosure retain the finite membership pattern and D, B or blank, so every smaller view is a deterministic restriction. The intervention does not affect the pattern. Within each visible pattern the active probabilities are complementary and the two labels are fair. Hence the binary entropy cancels in the difference. This statement uses finite reports, without assigning a Shannon entropy to a continuous address.

Let $s_y=\sqrt{1-|y|^2}$ and $d\mu=3\,d^3y/(4\pi)$. The normalized difference of public entropies per admitted offer, in the [paired gain convention](LOCAL_ENTROPY.md), is
$$
 C_B=16\int W_B QF(y)\,d\mu
    =\frac3\pi\int_B W_B h\,dV,\qquad h=4s_yQF(y).
$$
Per raw offer the answer has the extra factor $7/32$. For the tested centred quadratic, $QF=F/28$ and $h=s_y F/7$ is a degree-three harmonic. Since $(\Delta+3)h=-12h$ and $(\Delta+3)W_B=-3\cot a$, integration by parts gives
$$
 C_B=\frac{3\cot a\int_B h\,dV-\int_{\partial B}h\,dA}{4\pi}
 =\frac45 R^4\cos a\,h(c).
$$
Under the [fixed-volume conformal ruler](REGION.md#a-displaced-aperture-reads-the-local-variation) this equals $-\delta A|_V/(8\pi a_{\rm curv}^2)$.

**Independent check.** For the reversed XY ray and $R=32/257$, integrating the compiled gate and ticket gives **$+6.233713\cdot10^{-6}$** at the origin and **$-5.035915\cdot10^{-6}$** at the [balanced plus pilot](../scatter/RADII.md) $(1/2,1/2,0)$. The angular rule is exact through degree three and the numerical radial check agrees with the analytic result to $2\cdot10^{-16}$. Tests include six independent quadratic profiles. Shuffling activations away from the pilot makes the expected response zero. These are calculated probabilities. The uniform receiver supply, chart, matched pilot preparations, ticket rule, transmission and conversion to a proper ruler remain supplied. No physical area change was used in the admission gate.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor
.venv/bin/python -B -W error -m "$m.uniform"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_uniform"
~~~

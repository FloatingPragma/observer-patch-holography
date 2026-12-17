# A single sign detects the direction lost on taking a product

**2a · Source measurement.** The three rest axes predict **0.612465 ± 0.000340** for the sharp polarization projected onto pilot 55. A fresh oblique gate gives **0.612502 ± 0.000237**. The [six tilted unsigned measurements](../matter/NONLINEAR.md) give **0.612515 ± 0.000192**. A common fair flip of the two signals erases this projection while preserving every original rest [reference-bit](BIT.md) probability.

**2b · Conditional prediction.** The corresponding initial expansion comparison per drive is **0.048461 ± 0.000028**. The opposite-bearing difference of clock and pencil responses is **0.028139 ± 0.000016**. These are consequences in the specified scalar realization with the two-bank normalization. Only the source comparison has been simulated on the fork.

[Fixed design](DIPOLE_PLAN.md) · [Calculation](dipole.py) · [Counts](dipole.json) · [Checks](test_dipole.py)

## What D and H can determine

Use the [registered v5 opening](../README.md#2a--who-compares-what), Level 202 job 20261216-v5-r13952-02, shot 0, fork 204. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256
~~~text
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a
~~~
Run controlled follow-ups on fresh copies after preparation heralds. D (1600534782) and H (1600534556) match reports by opportunity index. H records D or B (1600534777) for an activation, otherwise blank. D keeps one uniformly chosen local score $S_1$ in place of the reference sign $Z$. The score is a signal answer times a pilot answer for the same uniformly drawn axis. Suppress the axis, pilot address, private control and unused scores. Each receiver setting $y$ uses two further pilot copies at the same address and the [uniform admission gate](../UNIFORM.md). Keep the bearing and activation bank distinct.

Let $m$ be the mean signal polarization and $D_2$ the symmetric cross moment of the two polarizations in a [pair](../matter/PAIRING.md). Each rest score is a sign. At pilot $v$ the randomly ordered scores satisfy
$$
 \mathbb E S_1=\mathbb E S_2=m\cdot v/3,\qquad
 \mathbb E Y=v^tD_2v/9,\qquad Y=S_1 S_2 .
$$
Given these moments $a,h$ the two-sign law is $(1+(l+t)a+lt h)/4$ for $l,t=\pm1$. The reference $Y'$ comes from a fresh pair at an independent stationary address. Its mean is $\mu=\operatorname{tr}D_2/54$ because the stationary second moment is $I/6$. The activation on sense $\sigma=\pm1$ has probability $1/2+\sigma g(Y'-Y)$. At the programmed $g=1/4$ all score pairs are admissible.

The gate probability given $v$ is $[3(1+y\cdot v)^2+(1-|y|^2)(1-|v|^2)]/16$. The stationary total is $7/32$, and inversion symmetry leaves only the cross term in the first moment, giving $\mathbb E[v\mid{\rm admit}]=2y/7$. Since $YS_1=S_2$, the two measured means on admissions are
$$
 U(y)=\mathbb E S_1=\frac{2m\cdot y}{21},\qquad
 C_\sigma(y)=\mathbb E[(2A-1)S_1]=2\sigma g(\mu-1)U(y).
$$
Thus $C_+=(\mu-1)m\cdot y/21$ for the quarter rule. The simpler $U$ needs neither $g$ nor $\mu$. Pairing with H tests whether the same signed signal enters activation.

For a sharp signal $u=(3,4,0)/5$ and for a shared fair sign times $u$, $D_2=uu^t$ in both preparations. At each address the entire product law coincides. Thus even a sequence of adaptive rest gates using fresh repetitions and the old $Z$, D/B/blank records has identical law by conditioning on each history. This requires a fresh common sign per pair. The new joint table on admission has total variation $|U(y)|/2$ between these two inputs, already attained by $S_1$ alone since $|C_\sigma|\le |U|$. At pilot 55 it is $7/240$. One binary tag suffices. Without a bearing, symmetric pooling erases this odd signal.

## Held comparisons and sampling

Average over four independent banks at each $y$, signing by bearing for $U$ and by bearing times sense for $C$. Use $y=4e_i/5$ for the three components and reserve $v_*=(7,7,-7)/16$ for the last gate. The [independent BIT calibration](bit.json) gives $\hat\mu=0.01852705\pm0.00012015$ for the common product law. The independent fair control uses its own BIT calibration. The entries below estimate $m\cdot v_*$ at $g=1/4$.

| Input | Projected from three axes | Held gate |
|---|---:|---:|
| Sharp | .612465 ± .000340 | .612502 ± .000237 |
| Reversed | −.612514 ± .000340 | −.612529 ± .000237 |
| Shared fair | .000009 ± .000265 | .000009 ± .000162 |
| Independent fair | .000006 ± .000260 | .000015 ± .000159 |
| Sharp with admission address shuffled | .000012 ± .000265 | −.000036 ± .000162 |

Shuffling replaces the matching gate address by an independent draw. Its zero is a broken comparison even though the sharp input remains polarized. The receipt applies the same arithmetic to that control only as a diagnostic. Its converted entries do not predict any physical null. On sharp inputs the three coupled estimates of $m$ are $(.599999,.799961,.000040)$ with respective half-widths $(.000276,.000300,.000202)$. The held sign alone gives $.612517\pm.000080$. The prior [unsigned counts](../receipt.json) give $.000020\pm.000192$ for the independent fair input. Neither tilted counts nor oblique counts calibrate the three-axis estimate.

The receipt stores aggregate multinomial counts in setting, bearing $(+,-)$, sense $(+,-)$, sign $(-,+)$ and label (D,B,blank) order, with negative-binomial rejection counts to $n=2^{38}$ admissions per bank. Conditional accepted answers are independent under this stopping rule. Each signed average has Hoeffding width $e=\sqrt{62/(4n)}+10^{-12}$ including numerical padding. For $\hat z=21\hat C/(\hat\mu-1)$ use $(21e+|\hat z|e_\mu)/(1-\hat\mu-e_\mu)$, then divide by axis radius and propagate absolute weights. The 40 means plus the two BIT means and two BIT contrasts have combined exception at most $88\exp(-31)$ under independent ideal sampling within each bank. The two older tilted estimates add $4\exp(-30)$. All sampling bounds exclude preparation and physical calibration errors.

If the common activation slope is unknown, the [independent BIT bound](BIT.md#a-check-on-the-strength-of-activation) gives $.2498008\le g\le .25$ for the sharp case. Dividing the programmed inference by $4g$ gives $[.612126,.613293]$. This calibration of the activation controller is separate from gravitational strength.

## What the scalar continuation would predict

Use the [canonical realization](../matter/NONLINEAR.md) with $K=4\alpha/7$ and the [two-bank conversion](../COMPLETION.md) $\alpha=1/(3\pi)$. Put $v_*=r\omega$, $s=\sqrt{1-r^2}$. For matched opposite drives, initial length ratios $\Lambda_\pm$, normal volume rates $\Theta_\pm$ and $b=\Lambda_+/\Lambda_-$, the exact initial combination is
$$
 -\frac23(\Lambda_+\Lambda_-)^{3/2}
 (\sqrt b\,\Theta_+-\Theta_-/\sqrt b)=\epsilon P,\qquad P=2Ks\,m\cdot v_*.
$$
For the outgoing chart $X=(Y,S)=(\sinh u+r\cosh u,r\omega,\cosh u+r\sinh u)$ let $Q=Y^t\left(\begin{smallmatrix}1&m^t\\m&D_2\end{smallmatrix}\right)Y$, $\delta=\operatorname{tr}D_2-1$. The log-length variation is $\varphi=-KS(Q-\delta/7)/4$. At $u=0$ a fixed pencil radius moves to coordinate $r(1-\epsilon\varphi)$, and emitter proper time advances by $(1+\epsilon\varphi_O)du$, $\varphi_O=K\delta/28$. Hence the [clock and pencil response](CONSTRAINT.md) is
$$
 H_\omega=\frac{\varphi-r\partial_u\varphi-(1-r^2)\varphi_O}{r^2}
 =\frac K4[1+r^2+2r^2m\cdot\omega-(1-r^2)\omega^t D_2\omega].
$$
At the central emission the spatial gradient of the conformal factor vanishes. Here $S_u=r$ cancels the extra central term after proper-time normalization. Omitting it from the clock conversion leaves a spurious $(1-r^2)\varphi_O/r^2$ on individual bearings. The odd comparison obeys
$$
 H_\omega-H_{-\omega}=Kr\,m\cdot v_*=\frac{r}{2s}P .
$$
The ratio removes the common gain. With only the BIT bound on $g$, the sharp forecasts widen to $[.048434,.048527]$ and $[.028123,.028178]$. The second forecast is a first variation. The [tests](test_dipole.py) also solve for fixed-area endpoints and difference their arrival rates. Those checks use the mathematical metric. The measured source leaves the physical metric coupling, amplitude, common clock, event and pencil identification open. A clock reading the canonical metric alone has zero first-order response. Arbitrary gravitational waves need not preserve the directional comparison.

From the repository root run
~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.cone
.venv/bin/python -B -m "$m.dipole"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_dipole"
~~~

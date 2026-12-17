# A common gain before activation on eleven filters

**2a · The held answer.** The first ten settings predict **38.000 ± 0.405** extra activations per million prepared offers on the withheld eleventh setting. Its measured difference is **38.005 ± 0.108**. The prediction compares raw counts with one trial definition and one controller amplitude. It needs no gain correction between settings. Sharing a discard coin within each pair passes every single-copy gain check but fails the held comparison.

**2b · Scope.** This tests the common source calibration in [BALANCE](BALANCE.md). The eleven filters are laboratory programs on one registered fork. Their interpretation as frames of observers moving relative to each other requires a separate measurement. The result supplies no proper area, elapsed time or gravitational strength.

[Plan fixed before simulation](EQUAL_PLAN.md) · [Simulator](equal.py) · [Joint counts](equal.json) · [Checks](test_equal.py)

## The observed trial

Use the [v5 opening](../README.md#2a--who-compares-what), Level 202 job 20261216-v5-r13952-02, shot 0, fork 204. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256
~~~text
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a
~~~
The archive supplies the opening. These are aggregate simulated follow-ups. On each fresh signal copy use the same A,C preparation, conditioned on the two initial heralds. D (1600534782) and B (1600534777) supply the comparison outcomes. For each paired offer record both controller marks in the H (1600534556) alphabet D, B, blank. The source test records the prepared marks **before** H's angular admission or any area mask.

For filter $i$ independently retain each passing copy with probability $k_i=d_*/d_i$, $d_*=7/128$. The native gains $1,1/8,1/2,7/32,7/128$ therefore require respective probabilities $7/128,7/16,7/64,1/4,1$. Apply this to both local copies and both reference copies. An original miss or a discard sets the corresponding score to zero. Keep the offer in the denominator and run the controller even when all scores vanish.

At a common address $v$ form the product $Y$ of two independent signal times pilot signs, drawing a fresh uniform axis each time. Form $Y'$ similarly at an independent stationary address with the [57 pilot weights](../panel.py). At $\epsilon=1/36$ the two controller choices give
$$
 p_\pm(Y,Y')=\tfrac12\pm(Y'-Y)/4 .
$$
The paired simulation uses the same decision uniform and fair D/B bit on the two signs. This matching reduces the sampling variance. It requires access to the same classical scores for both decisions. The marginal difference is independent of the matching.

## Why a single gain works

Let the native passing rate and the vector of signed rates be $d_iE_i,d_ib_i$. The simulator computes them from the native filter and terminal effects, including every failure branch. Independent retention gives
$$
 \Pr(|Y|=1)=d_*^2E_i^2,\quad
 \mathbb E[Y\mid v]=d_*^2(b_i\cdot v)^2/9,\quad
 \mathbb E Y'=d_*^2|b_i|^2/54.
$$
Write $F_i(v)=|b_i|^2/6-(b_i\cdot v)^2$. The raw difference of active fractions is $\Delta_i(v)=2d_*^2\epsilon F_i(v)$. In particular, the central **pilot** $v=0$ has
$$
 s_i=|b_i|^2=6F_i(0)=108\,\Delta_i(0)/d_*^2 .
$$
The independent unsigned bank counts double keeps per offer and divides by the same $d_*^2$. For the sharp input $u=(3,4,0)/5$, [Ray.normal](../Ray.lean) gives $s_i=E_i^2=(t_i+w_i\cdot u)^2$ for the filter normal $(t_i,w_i)$. Independent fair polarizations give $s_i=|w_i|^2$ and $E_i^2=t_i^2=s_i+1$.

A central **receiver** differs from a central pilot. With $a_v$ the stationary weights times $F_i(v)$, the rational [checks](test_equal.py) verify $\sum a_v=\sum a_vv=0$. For $M=\sum a_v vv^t$, they verify $-2\operatorname{tr}M/7=|b_i|^2/168$ and $2(3M+I\operatorname{tr}M)/7=-b_ib_i^t/28$. Thus the [accepted angular mean](../SCREEN.md) at any certified $y$ gives $q_i(y)=F_i(y)/28$. This is a profile implication. Only the central pilot is sampled here.

At the receiver the two activation probabilities are $1/2\pm d_*^2\epsilon q_i(y)$. Their binary entropy terms cancel exactly. The [paired action-mask coefficient](BALANCE.md) still uses a common division by $2d_*^2$ on the entropy difference in bits. Without removing the common attenuation, every half difference is reduced by $d_*^2=49/16384$. This is a supplied common throughput, distinct from the probability that a particular signal passes.

## A held prediction and its failure control

The first ten contraction rows invert the symmetric tensor. For the held normal $(9,4,-4,0)/7$, even the raw activations satisfy the shorter prediction
$$
 \Delta_{10}=\frac{-710\Delta_0+3008\Delta_1-448\Delta_2+
 1280(\Delta_3+\Delta_4)-2205\Delta_7}{2205}.
$$
The check verifies this on all ten independent monomials of the normal. Rows are indexed from zero. No unknown polarization enters the weights.

| Input and keep coins | First ten predict | Eleventh signed | Eleventh unsigned |
|---|---:|---:|---:|
| Sharp, independent | 1.372239 ± .014595 | 1.372439 ± .003882 | 1.372247 ± .000037 |
| Independent fair, independent | .653150 ± .014594 | .653191 ± .003882 | 1.653054 ± .000037 |
| Sharp, shared inside each pair | 5.831808 ± .032116 | 5.488994 ± .007763 | 5.488980 ± .000073 |

The table uses the common units above. The sharp target is $1681/1225$. All eleven sharp signed intervals overlap the independent equal-gain unsigned intervals and the [older native unsigned intervals](../receipt.json) after their separate original calibration. The older held count gives $1.372222\pm.000712$.

**Why the wrong coins matter.** For an address-independent keep policy independent of the native scores and pass flags, with both keep marginals $k_i$, let $c_i$ be the probability of keeping both given two native passes. Use independent copies of this policy for the reference and local pairs. Both contractions are multiplied by $c_i/k_i^2$. A common factor on all sharp settings must equal one since one setting has $k_i=1$. Hence independence within each pair is necessary in this class. A shared coin has $c_i=k_i$ and leaves all single-copy passing rates unchanged. It preserves the sharp signed versus unsigned agreement within each frame. It violates the held tensor identity by **exactly $26504/77175$** in common units. This control separates joint calibration from marginal calibration.

## Counts and error

Each frame and case uses $N=2^{46}$ paired draws and a fresh unsigned bank of the same size. Counts are multinomial draws of the integrated finite experiment. Each of the first two indices of the joint histogram records (native passes, retained copies) for the local and reference pair in order $(0,0),(1,0),(1,1),(2,0),(2,1),(2,2)$. The last index lists D plus only, D minus only, D both, B plus only, B minus only, B both, both blank. The unsigned histogram uses the same six statuses.

For $X=A_+-A_-$, the shared decision uniform gives $\mathbb E X^2=\mathbb E|Y'-Y|/2\le\Pr(|Y|=1)$. Bound the latter by $V=c_i\min(1,d_i(t_i+|w_i|))^2$. The same variance bound holds for unsigned double keeps. Use Bernstein half-width $\sqrt{62V/N}+62B/(3N)$ plus numerical padding, with $B=2$ signed and $1$ unsigned. For a single-copy rate use the retained fraction in each pair with $B=V=1$. The 99 new estimates and eleven older unsigned estimates have joint sampling exception at most $220\exp(-31)$. Linear predictions use absolute weights. These sampling errors exclude apparatus and calibration uncertainty.

From the repository root run
~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.matter
.venv/bin/python -B -m "$m.equal"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_equal"
~~~

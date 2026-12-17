# A round angular ruler from two exchange signs

**2a · Observer reading.** At fork 204 the odd exchange frequency on two independent launches measures their angular separation. The six signed axes determine the full tangent metric on the calibrated launch family without using a clock. Repeating the identical comparison with the projected means resolves a larger meridional length at all nine tested overlaps.

**2b · Scope.** This supplies an independent round ruler for the [overlap test](OVERLAP_PLAN.md). Identifying the surveyed launches with the same events as the angular and clock records, and the recovered lengths with proper lengths in a shared geometry, are additional premises.

[Analysis](chord.py) · [Counts](chord.json) · [Checks](test_chord.py)

## What is counted

Use the [World opening and matched arms](../sky/METRIC.md) of v5 Level 202 job `20261216-v5-r13952-02`, shot 0, [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The homes D,B,A,C,H,J,U have suffixes 782,777,730,731,728,776,729 after subtracting 1600534000. The receipt verifies the opening and extract. The counts are simulated follow-ups.

Prepare the spare neutral on U before the trial. Retain failed attempts and retry on fresh copies. On ready trials use the recorded AC eligibility with $q=1/2$. BD gives a blank. Prepare two independent mixtures with means $R n,R m$ on DB and AC as in [the ordered exposure](../skysource/boosted.py). Launch efficiency is $1/2$ on each rail. Use the common [XY filter](../skyboost/README.md), $K=(4I+X+Y)/8$, with a sharp question at every indicated helper. The surviving pair undergoes the disjoint comparison once. Count **both** odd outcomes, $+-$ and $-+$.

The [independent return calibration](../skyboost/README.md#independent-checks) gives $\mu=|\det K|^2/16=49/16384$ on an admitted input. The physical odd effect on the two messages is the [antisymmetric projector](../skysource/README.md#why-the-middle-line-works). Its expectation on independent inputs of means $u,v$ is $(1-u\cdot v)/4$. The common filters multiply the weight by $|\det K|^2$ and the two preparations by $1/4$. Thus the expected odd frequency per ready trial, divided by $q\mu$, is
$$
 Y(n,m)=1-R^2 n\cdot m.
$$
The admission factor occurs once. Conditioning on both filters passing would change this law.

## All directions from six settings

For the affine single-launch channels and fixed two-input effect the general reading is $Y(n,m)=c+a\cdot n+b\cdot m-n^t Hm$. The experiment measures all 36 ordered pairs of the signed poles $\pm e_i$. Each two-by-two block gives its constant, left, right and mixed coefficients by signed averaging. In particular
$$
 H_{ij}=-\tfrac14\sum_{s,t=\pm1}st\,Y(se_i,te_j),\qquad G=(H+H^t)/2.
$$
No target radius or projection enters this inverse. The largest observed single-axis term in the three launch surveys is below $1.43\times10^{-5}$. The symmetrized squared chord
$$
 Y(n,m)+Y(m,n)-Y(n,n)-Y(m,m)=(n-m)^tG(n-m)
$$
cancels every offset and skew term exactly. Its tangent in any unit bearing direction $n$ is $v^tGv$ for $v\perp n$. The true launch metric has $G=R^2I$. Multiply by the common $qL^2$ to use the [sky length calibration](../sky/METRIC.md).

This continuation to arbitrary bearings follows from the bilinear response, checked on all sixteen Pauli coefficients. The six poles are the preparations sampled. Other bearings use the [closure of preparable directions](../sky/directions.md) with their own preparation costs. The extension requires the same affine preparation map, with independent randomizations on the two arms. An arbitrary untested dependence of the controller on the bearing would invalidate it.

## Projection control

Use the same reader on independently prepared pole means $RMn$ with $M=I+ww^t/(1+\gamma)$, $\gamma=9/7$, $w=(4/7,4/7,0)$. These six known-label preparations all lie within the signed-pole octahedron. The tests check their means against the [angular shutters](views.py). The control changes the launch mixture. It does not require an unknown projected record to be copied. Each control bank estimates $G_{\rm proj}=R^2(I+ww^t)$.

| $R$ | Measured $\operatorname{tr}G/3$ | Range of launch eigenvalues | Largest projected eigenvalue | Smallest measured meridian excess |
|---|---:|---:|---:|---:|
| 47/64 | 0.539306 | 0.539301–0.539310 | 0.891508 | 0.016514 |
| 48/64 | 0.562498 | 0.562490–0.562504 | 0.929848 | 0.054853 |
| 49/64 | 0.586187 | 0.586180–0.586197 | 0.969004 | 0.093974 |

For each shared $y=5/8,3/4,7/8$ choose $e=w/|w|$, $n=c e+s e_z$, $c^2=(y-R^2)/(R^2|w|^2)$ and $s=\sqrt{1-c^2}$. On the orthonormal tangents $s e-c e_z$ and $e\times e_z$ the projected metric exceeds the round one by $\operatorname{diag}(\gamma^2 R^2-y,0)$. The nine tangent comparisons in the receipt follow from the two independently measured matrices. Even the smallest meridional excess exceeds the simultaneous error of 0.000251 for the difference. These data distinguish the projected ruler from the round one without any time correction.

## Sampling and replay

Each input pair has $N=11{,}488{,}774{,}559{,}619$ ready trials, the smallest integer with $D=Nq\mu\ge 2^{34}$. The code draws aggregate multinomial counts directly. This is a numerical resolution test with a large declared budget. Each row contains the BD blank, two launch failures, twenty ordered helper failures and four terminal signs. The four pretrial setup failure counts are separate. The comparison uses fresh copies independent of any Z clock calibration.

The probability of the combined odd event is at most $2q\mu$ for product launches. Bernstein's bound with $l=30$ gives error $2\sqrt{l/D}+2l/(3D)$ on a normalized odd rate. A signed four-cell average has variance at most $1/(2D)$ and individual bounded contribution $1/(4D)$, giving error $\epsilon=\sqrt{l/D}+l/(6D)$. For all 216 odd rates and 216 coefficients the combined failure bound is $864e^{-30}<10^{-10}$. Entry errors imply operator error at most $3\epsilon<0.000126$ on every unit tangent simultaneously. The bound covers sampling under the stated preparation efficiencies and exact gain calibration.

From RER run

~~~sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.scopes.chord
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/scopes/test_chord.py
~~~

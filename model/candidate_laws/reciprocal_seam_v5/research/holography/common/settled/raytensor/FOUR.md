# Four angular profiles determine a conformal cubic

[Reader](four.py) · [Receipt](four.json) · [Tests](test_four.py) · [Geometry and units](REGION.md)

**Result.** Use the rest, positive X, positive Y and positive Z activation banks. Their spatial profiles predict the seven omitted orientations, including all 399 local signed contrasts per preparation. On the reversed XY tilt the ray prediction changes sign between the centre and a displaced ball. The independent counts give the same sign change. A fair mixture gives two positive readings.

## 2a · What the observers can check

Use [World fork 204](REGION.md#2a--a-comparison-on-the-paired-world-records), Level 202 job 20261216-v5-r13952-02, seed 2026120202 shot 0. [Opening manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. The [activation counts](receipt.json) are simulated follow-ups conditional on the two heralds. The comparison uses the registered D, B and blank terminal reports on matched copies, ordered on the receivers' own records. Time intervals play no role. This is a secondary analysis of existing trials. The four input cuts use the first bank. Each omitted cut uses its independently drawn second bank. The fit never receives the source direction, unsigned readings or omitted counts.

For each pilot setting $v_j$ and filter gain $d$, take $y_j=18$ times the signed active count difference divided by $nd^2$, keeping every miss. The [paired experiment](experiment.py) predicts a centred quadratic
$$
 F(v)=\operatorname{tr}D/6-v^\top Dv .
$$
The analysis allows an arbitrary symmetric $D$. Use the [57 stationary weights](panel.py) $w_j$ to form
$$
 \widehat D=\sum_j w_j[8(1-|v_j|^2)I-24v_jv_j^\top]y_j,\qquad
 \widehat l=6\sum_jw_jv_jy_j .
$$
The equilibrium covariance is $I/6$. Its fourth moment is the sum of the three Kronecker pairings divided by 48. Substitution gives $D$ on every such quadratic, zero on constants and linear terms, and $l=0$ for any even profile.

Use the [balanced plus pilot](../scatter/RADII.md) $v_*=(1/2,1/2,0)$, aperture $\sin a=1/8$. It has zero time shift on reversed XY since $w\cdot v_*=0$ in that frame. The entire rim remains in the common patch, since $s'\ge(\cos a-\sin a)/\sqrt2>.61$ and $|w\cdot v'|\le|w|\sin a<.11$. For this ball the [normalized single-ball reader](REGION.md#a-displaced-aperture-reads-the-local-variation) is
$$
 \widehat L=\operatorname{tr}\widehat D-6v_*^\top\widehat Dv_*+
 \frac{27}{\cos a}v_*^\top\widehat l .
$$
The last term keeps dipole noise. The first reflected eigenvalues on these centred even and odd inputs are $1/28$ and $2/7$. Summing visits after launch and dividing by the registered $4/27$ gives the two profile factors $C/4$ and $27C/10$, with $C=16/(3\pi)$. The [test](test_four.py) checks every linear coefficient against a separate rim and volume integration.

| Input and reversed XY reading | Four-cut prediction | Omitted counts |
|---|---:|---:|
| Ray, centre | 1.37366 ± .03577 | 1.37348 ± .05909 |
| Ray, displaced | −1.56727 ± .02729 | −1.56482 ± .08046 |
| Mixture, centre | .65587 ± .03576 | .65537 ± .05909 |
| Mixture, displaced | .65346 ± .02728 | .65870 ± .08046 |

Across both inputs the largest absolute discrepancy among the 798 omitted individual settings is .265 of its bound or less. The 84 omitted matrix entries and all 66 dipoles pass. Deliberately reading the positive XY bearing in place of reversed XY shifts the displaced even comparison by more than seven units for the ray and more than one unit for the mixture.

**Widths.** Combine repeated uses of each count before propagation. In a linear comparison $\sum a_{ij}y_{ij}$ use $p_i=\min(1,d_i(\gamma_i+\sqrt{\gamma_i^2-1}))$. The probability of unequal activity is at most $p_i^2$ by the [paired score bound](REGION.md). Set
$$
 V=\sum_{ij}\frac{(18a_{ij}p_i/d_i^2)^2}{n_i},
 \qquad b=\max_{ij}\frac{36|a_{ij}|}{n_i d_i^2}.
$$
Bernstein gives width $\sqrt{60V}+20b$. The union bound is below $3\cdot10^{-10}$ for the stated fixed family of fewer than 1,200 comparisons. This covers simulated counting error conditional on independent offers and the calibration. It supplies no protection against choosing a new family after inspecting outcomes.

## 2b · Finite uniqueness and its limit

Assume [the common unit de Sitter chart](REGION.md#2b--what-glues-under-the-geometric-hypothesis), matched cuts and the conformal first variation $h=-CP/4$, with $P$ the restriction of a homogeneous ambient cubic. Put $X=(Y,s)$, $Y=(t,x,y,z)$, $Q=X^2$ with time negative. Adding $Q$ times a linear form changes $h$ by a first harmonic on $Q=1$, a pure coordinate variation. Eliminating $s^2$ modulo $Q$ gives the unique representative
$$
 P=A_3(Y)+sY^\top B Y .
$$
On the cut of normal $(\gamma,w,0)$ write $Y=L v$ with $L$ the stack of $w^\top$ above $I+ww^\top/(1+\gamma)$. The even and odd restrictions are $s v^\top L^\top B L v$ and $A_3(Lv)$. The normalized normal response is $(\Delta_{S^3}+3)P/2$. Its even part is $s(\operatorname{tr}D-6v^\top Dv)$ with $D=L^\top B L$.

**Why four suffice.** A cubic on the cut splits into harmonics of orders one and three. The normal response kills the first and multiplies the third by $-6$. Thus knowing the full profile on an open patch fixes its cubic modulo the cut quadratic $s^2+|v|^2$ times a linear form. Equivalently, the difference of two agreeing representatives is divisible by this quadratic on each cut. The reduced representative has degree at most one in $s$, so both its pieces vanish there. A homogeneous polynomial in $Y$ vanishing on a hyperplane is divisible by its linear equation. Four distinct cut factors force both pieces to vanish. Three suffice for $B$ alone. The product of three cut equations is an odd cubic invisible on those three.

| Number of input cuts | Even rank out of 10 | Odd rank out of 20 |
|---|---:|---:|
| 1 | 6 | 10 |
| 2 | 9 | 16 |
| 3 | 10 | 19 |
| 4 | 10 | 20 |

The reader verifies these ranks over the rationals. It stacks the 24 upper triangle entries of the four measured matrices, with design $J:B\mapsto(L_i^\top B L_i)_i$, and uses the exact left inverse $(J^\top J)^{-1}J^\top$. At the vertex the associated tensor is $B-\operatorname{tr}_\eta(B)\eta$. The inferred time-time entries are $.99971\pm.02395$ for the ray and $.00306\pm.02395$ for the mixture. The receipt gives all ten components with widths.

**Which premise was checked.** The fitted coefficients are the even sector only. The paired preparation has an even expected profile by the independent sign product. An odd dipole left by the finite relay is a second harmonic after multiplying by $s$. It cannot measure a general odd third harmonic. Identifying the entire spatial normal response with this calibrated relay would set $A_3=0$ by the four-cut theorem. An unobserved odd sector is still possible without that premise.

**A higher-degree control.** Add to $P$ the smooth quintic
$$
 s\,q(Y)=s\,t(5t-3x)(5t-3y)(5t-3z)/64 .
$$
It vanishes on all four input slices. On reversed XY put $q_*=q(Lv)$. At $v_*$ the spherical harmonic components of $s q_*$ divided by $s$ are $r_1=\Delta^2q_*/384$, $r_3=(\Delta q_*-32r_1)/20$, $r_5=q_*-r_1-r_3$ with Euclidean derivatives in $v$. These follow by tracing the homogeneous harmonic decomposition in four spatial coordinates. The fifth spherical mean factor is $\sin(6a)/(6\sin a)$. Integration gives the displaced shift
$$
 -[24r_3+(64-\tfrac{640}7\sin^2a)r_5]/4
 =126705/1075648\simeq .11779 .
$$
An independent angular and radial integration verifies the shift. The measured relay minus cubic prediction is $.00244\pm.08496$ and $.00524\pm.08496$ respectively. This distinguishes the two calibrated forecasts. An independent physical area reading would be needed to choose between actual rulers. Other smooth functions, including the product of all eleven cut equations, can evade every tested slice.

## Replay

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor
.venv/bin/python -B -W error -m "$m.four"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_four"
~~~

The first command checks the receipt. Add --write to regenerate it.

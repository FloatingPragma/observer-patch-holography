# Which nested readings determine curvature?

**2a · Recorded responses.** Compare the [three regional instruments](../PLAN.md) on the [same 98 paired changes](../records.json). The exterior and interior homes agree which field changed at their contact 11. The resulting four regional entropy derivatives depend on the instrument.

**2b · Geometric inference.** For a positive compact perturbation of a conformal vacuum, **three proper radii** identify the static curvature within the flat and de Sitter models, with no energy or width normalization. For a signed perturbation, four suffice except for one explicit ambiguity even infinitely many radii cannot break. Of the tested 294 profiles, the 253 nonzero profiles all fail the four-radius fit even allowing signed sources. This tests a conditional identification of the records with a vacuum-ball first law. It does not rule out curved geometry in the law.

[Reader](radial.py) · [Numerical receipt](result.json) · [Independent tests](test_radial.py)

## The comparison and its domain

Job `20261216-v5-r13952-02`, [Level 202 manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`, shot 0. Only the occurrence of field 340 and its primary history come from the archived shot. The 98 pairs are exact conditional comparisons of matched copies. Each pair keeps the other fifteen signed fields fixed and increases the electric term by $1/2$. The derivative is per unit increase in the transfer probability at the pair's conditional reference. No elapsed duration is assigned to a service.

Centre at 1113, adding 1,597,150,000 to short home addresses. The fitted radii $3/4,21/20,6/5,8/5$ select successively larger sets of homes. **Treating these as proper distances on a common static rest slice is a hypothesis.** The tests with all four also require that one and the same perturbation for each column be confined inside the smallest ball. This is a substantial extra condition. Only the last two cuts enclose both endpoints 790 and 796. A separate test below uses just those cuts and only assumes containment there. Endpoint inclusion alone does not locate all of the inferred stress.

Use the [ball first law](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L5361), with the stipulated conformal vacuum kernel in a static patch. Assume the same normalization at each radius. With $k=1/b$, sectional curvature $k^2$, $0<kR<\pi/2$, write
$$
 s(R)=\frac{2\pi}{k}\frac{C-E\cos(kR)}{\sin(kR)},\qquad
 C=\int\cos(kr)\,dE(r),\qquad E=\int dE(r).
$$
At $k=0$, $s=\pi(RE-M/R)$ with $M=\int r^2\,dE$. The measured entropies are candidate responses. The physical stress assignment, common vacuum and geometric modular normalization remain hypotheses. Geometric, collar and instrument errors must be included when using the margins below.

## Two radii predict the third

Set $X_k(R)=2\tan(kR/2)/k$, taking $X_0=R$. Then
$$
 s=A X+B/X,\quad A=\pi(C+E)/2,\quad B=2\pi(C-E)/k^2
$$
with flat coefficients $\pi E,-\pi M$. Any two distinct readings fix both coefficients at any trial $k$. In the signed class every such pair of coefficients is attainable by placing signed increments at two different radii inside the first cut.

For $i<j<l$ put $a=X_i/X_j$, $b=X_l/X_j$. The middle prediction is
$$
 m_j=p s_i+q s_l,\qquad
 p=\frac{a(b^2-1)}{b^2-a^2},\qquad q=\frac{b(1-a^2)}{b^2-a^2}.
$$
Both coefficients are positive. At fixed $k$ the **exact minimum common absolute error** allowing a signed pair of moments is
$$
 e(k)=\max_{i<j<l}\frac{|s_j-p s_i-q s_l|}{1+p+q}.
$$
For a triple this follows by moving the middle and ends oppositely. Each reading with its error defines a closed strip in the two coefficient coordinates. Intersection of every three gives a common point by the planar Helly theorem. For different tolerances require $|s_j-m_j|\le e_j+p e_i+q e_l$ on every triple. A tested family must allow some common $k$. These are slope errors conditional on fixed radii. With uncertain radii allow their entire admissible range, preserving ordering and common support.

### Positive source, unique curvature

Take nonzero $dE\ge0$ strictly inside $R_i$. Then $s=A(X-\mu/X)$ with $A>0$ and $0\le\mu<X_i^2$. Indeed $\mu$ is the average of $X_k(r)^2$ with weights $(1+\cos kr)dE$, or its flat limit. The endpoints are feasible exactly if $s_i>0$ and $s_l/s_i\ge X_l/X_i$. A shell at $X_k(r)=\sqrt\mu$ realizes the fitted moments. The right hand ratio increases strictly in $k>0$ since $z/\sin z$ increases, leaving an interval beginning at zero. Thus two radii generally give a bound. Equality at the flat lower bound forces the flat centred source.

On this feasible interval $m_j(k)$ **decreases strictly**. The interpolant solves
$$
 L_k s=s''+k\cot(kR)s'-k^2\csc^2(kR)s=0
$$
with the limits $1/R,1/R^2$ at zero. Let $s_h,s_g$ be interpolants with the same endpoints, $h>g$. Since $s_h,s_h'>0$, $k\cot(kR)$ decreases and $k^2\csc^2(kR)$ increases, $L_g(s_h-s_g)>0$. Their difference vanishes at both ends, so it cannot have an interior nonnegative maximum. This proves the strict inequality. Check the feasible endpoint values of $m_j$ and bisect. If the middle reading lies outside that range there is no solution. With errors, apply monotonicity to every admissible endpoint pair and the positive weights in the interpolation.

**Synthetic resolution control.** Use $k=1/2$, $A=1$, $\mu=1/8$ on the four cuts. With tolerance $10^{-5}$ per entry, cuts 1, 2 and 4 force $0.499<k<0.501$. All permitted endpoint perturbations are feasible through 0.501 and the normalized residuals at the two bracket ends have opposite signs with magnitudes above $10^{-5}$. Cut 3 has the predicted value 1.13632224. The flat fit needs at least 0.00991182 absolute error. This is a designed positive control.

### Signed source, one exact ambiguity

For any two distinct curvatures the two moment planes in three readings intersect in at least one nonzero vector. Four distinct static radii leave just the following exception, besides the identically zero profile.

For candidate reciprocal radii $h>g>0$, multiply the profile difference by $\sin(hR)\sin(gR)$. The result is a combination of sines at frequencies $h,g,h+g,h-g$. A nontrivial combination of $m$ distinct such frequencies has at most $m-1$ distinct positive zeros here. To see this, put $v=\sin(\omega R)$ for one frequency. It stays positive because $(h+g)R<\pi$. Applying
$$
 (\partial_R^2+\omega^2)y=[v^2(y/v)']'/v
$$
removes that mode and costs at most one zero. Between successive zeros of $y/v$ lies a derivative zero, and $v^2(y/v)'$ also vanishes at 0 because $y$ is smooth and odd. Rolle's theorem gives the claim by induction. Hence four matching readings force equality identically. In the flat comparison $g=0$, the product $R\sin(hR)$ gives the basis $R,R\cos(hR),\sin(hR),R^2\sin(hR)$. Three applications at frequency $h$ annihilate the last three terms and leave a multiple of $R$. Four zeros force that multiple to vanish. On the remaining terms the same operator lowers the chain $R^2\sin(hR),R\cos(hR),\sin(hR)$ successively, so all coefficients vanish.

For $h\ne2g$ the four positive frequencies are distinct and the four coefficients can vanish only for two zero profiles. At $h=2g$ the common nonzero profiles are exactly the multiples of $\cot(gR)$, since
$$
 C_h=-E_h,\qquad C_g=0,\qquad E_g=E_h/2
$$
give $s=-2\pi E_h\cot(gR)/h$, and the collision lowers the rank by one. Distinct interior shells with signed weights realize these moments. Even infinitely many radii leave this alias. A common independently measured nonzero total energy in the same units breaks it. These comparisons determine curvature in the supplied ruler units only.

## What the 98 pairs say

**Fixed four radii and common inner support.** For a constant profile $S$, each normalized triple error is
$$
 |S|\frac{1-a}{1+a}\frac{b-1}{b+1}.
$$
As $k$ increases $a$ decreases and $b$ increases. The best curvature is flat. The largest flat factor is $11/318$ on cuts 1, 2 and 4. For any triple ending in two zeros use $a\ge(\pi/4)R_i/R_j$, from $1\le X/R\le4/\pi$. Choosing cuts 2, 3, 4 if the second entry is nonzero, otherwise 1, 2, 4, gives $a>1/2$ and $b\ge4/3$. Then $p\ge14/55$ and $1+p+q<2$. This gives error at least $7/55$ times the first magnitude in that triple. A negative third entry with nonnegative neighbours costs at least half its magnitude.

| Profile | Cases | Implication at these radii |
|---|---:|---|
| Constant positive | 98 | At least $(11/318)\log(4/3)$ |
| Negative third between nonnegative neighbours | 22 | At least $(\log 2)/12$ |
| Two terminal zeros, nonzero elsewhere | 133 | At least $(7/55)(\log 2)/3$ |
| All zero | 41 | Both moments vanish, curvature undetermined |

The common floor over the 253 nonzero profiles is **0.009951266657 nat**, attained in the flat signed class for the $d=4$ changes. All values use the exact logarithms of the integer multiplicities in [the regional comparison](../compare.py). No density or energy was fitted to the slopes.

**Just the last two radii, common energy.** Allow arbitrary signed radial distributions confined to cut 3. If all 98 electric rises of $1/2$ give the same total energy through one nonzero conversion, then $s_4-\rho s_3$ must be common, where $\rho=\sin(kR_3)/\sin(kR_4)$ ranges from $3/4$ to $\sin(3\pi/8)$, upper end excluded. This follows by subtracting the two ball formulas. At fixed $k$ the least entry error to equalize these values is their range divided by $2(1+\rho)$.

* Signed changes give constants from $\log(4/3)$ to $\log2$. The infimum error is $(1-\rho_{\max})\log(3/2)/(2+2\rho_{\max})=0.00802134$ nat.
* Adding own loads gives $s_4=0$ and $s_3$ from $-\log(2)/3$ to zero. The minimum error is $\log(2)/14=0.04951051$ nat at flat curvature.
* Both ends' loads give two zeros for every pair. Exact agreement forces zero energy. Without a lower bound on the energy conversion there is no positive error floor for this case.

This tests the extra identification of the electric reading with the entire stress increment, independently of the more restrictive four-ball support test.

### Without supplying any radii

The [rank test](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2566) extends to all these constant curvatures. Columns from sources confined inside the same smallest region must be combinations of the two radius vectors $X$ and $1/X$. For own-load readings, put $t=\log2$, $u=\log(3/2)$. On the first three cuts the three pairs $(220,208),(178,172),(144,140)$ have columns
$$
 (t,0,0),\quad(t,t,0),\quad(u,u,-t/3).
$$
The **exact entrywise distance of the 98-column matrix to rank at most two** is $t/(6+3u/t)=0.08938197754$ nat. Indeed a left null vector of a repaired three-row matrix, normalized in absolute sum, must have dot products at most the entry error $e$ with these columns. Its component bounds are $e/t,2e/t,3(1+u/t)e/t$, giving the lower bound. The vector $(1,-2,-3(1+u/t))$ attains it after normalization. The reader checks every column against this vector. Subtract its normalized dot product times the component signs from the three entries of each column. This achieves the bound and leaves the zero fourth row unchanged. This last construction attains rank two only. Compatibility with a ball is stronger.

**Positive inverse for two independent columns.** At three radii let $v_i$ be the pair of signed responses. Their ordered determinants have a common sign and magnitudes $a,c,b$ for pairs 12, 13, 23. Each equals the same constant times $\sinh(\log(X_j/X_i))$, hence $c>a+b$. Conversely these signs and strict inequality suffice. Recover
$$
 \cosh\log(X_2/X_1)=\frac{c^2+b^2-a^2}{2bc},\qquad
 \cosh\log(X_3/X_2)=\frac{c^2+a^2-b^2}{2ac}.
$$
The positive log gaps give the three determinant ratios, so fitting the two moment coefficients on the first two rows forces the third. Independent column units cancel. Given a proper ratio $R_2/R_1$, strict monotonicity then determines $kR_1$ if feasible. Without any ruler this determines the corrected ratios only.

## Replay from RER

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.nesting.curvature
d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/nesting/curvature
.venv/bin/python -B -Werror -m "$m.radial"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true -p no:cacheprovider "$d"
~~~

# What do 33 and 38 need to score their two reports together?

**2a and 2b · OPH-15 calibration.** Before revealing the two last doors, give the scorer only the four outer replies. This fixes a sharp ceiling on the uncertainty of the pair. The [new F and A47 comparisons](DENSE.md) and [D1 and D47](FRAMES.md) attain it exactly. D2 misses it despite agreeing with D47 on the complete local report table at 33 and all mean work predictions. The difference is measurable on the matched issue books.

**Follow-up.** [Crossing the purchases at three leaves](CROSSED.md) realizes two independent changes at fixed local tables and tests when unsigned reports alone give the ceiling.

[Replay](together.py) · [Local predictions](LOCAL.md) · [One-centre ceiling](MASKS.md#3-the-common-first-variation) · [Reference law](../../../../SPEC.md)

## A ceiling for a connected group of observers

Consider a finite connected set of workers, with internal links in both directions and numbered exterior doors. Use the ordinary three-door workers here. Assume distinct exterior tips for the boundary report. Let $Y$ tell which tips last paid inward. Count internal assignments $J$ of one last door per worker, excluding doors to inward tips and every directed cycle inside. Any extra constraints of an experiment can only reduce this count. The entropy below is Shannon entropy in nats, given exactly $Y$. No sampling time or global clock enters.

Let $L$ be the internal graph Laplacian plus the diagonal counts of outer doors. Let $D_Y$ subtract one available exit at the receiving worker for each inward report, so the remaining matrix is $L-D_Y$. The count is
$$
 Z(Y)=\det(L-D_Y).
$$
Indeed each row is the sum of incidence rows for its allowed doors. Choose one per row by multilinearity. Rows along a directed cycle sum to zero. Otherwise ordering the workers by distance in edges to their chosen exits gives triangular determinant one. Every proper subset of exterior doors leaves a possible exit from the connected region. The full subset is impossible.

Write $p$ for any distribution on the allowed records. With $U_Y$ uniform on the $Z(Y)$ assignments and $C(Y)=\log[Z(\varnothing)/Z(Y)]$,
$$
 H_p(J\mid Y)+E_p C(Y)
 =\log Z(\varnothing)-E_p D_{\rm KL}(p(J\mid Y)\Vert U_Y).
$$
This follows by expanding the conditional relative entropy. At a strictly positive uniform-conditional reference, the first variation of the left side vanishes on every differentiable two-sided change of the record frequencies, even if subsequent assignments are nonuniform.

**Every boundary coincidence contributes.** There is a unique expansion
$$
 C(Y)=\sum_{\varnothing\ne S\subseteq Y} c_S,\qquad c_S>0
$$
over nonempty proper subsets. To see positivity, put $G=L^{-1}$. Its entries are strictly positive by connectivity and the exit condition, for example by summing visits of a walk stopped at the exterior. For proper $Y$, $G^{1/2}D_YG^{1/2}$ has spectrum in $[0,1)$ because $L-D_Y$ is positive definite. Thus
$$
 C(Y)=\sum_{j\ge1}\frac1j\operatorname{tr}[(GD_Y)^j].
$$
Expand the diagonal counts as sums over individual marked tips. Every term is positive. Group cyclic lists by the set of distinct tips they use. Every nonempty $S\subseteq Y$ occurs already at length $|S|$ and has the same coefficient wherever it occurs. Subtraction over smaller subsets proves uniqueness. For one worker the single and pair prices are $\ln(3/2)$ and $\ln(4/3)$. This recovers the directional information cost at 33 and states how the count changes when a link goes inside the boundary.

This is a record ceiling. Identifying $E C$ with an independently measured physical area would require another argument. The determinant here counts exit choices. It has no assigned units of proper volume.

## Four exterior replies

Use the same seventeen workers after the Level 2 seed 1492 settlement with 14 million at 58. Each trial begins with a grant to 33. At 1, 37 and 7 use the specified local replacement schedules. Match the ends of trials by directed payment ordinal as in [FRAMES](FRAMES.md#three-readings). On each book a turn is three issues. The last report on a book may remain unchanged through several trials. Let $Y$ consist of the inward replies from 96 and 0 at 33 and 35 and 37 at 38. Let $i,j$ count them on the respective sides, $n=i+j$, and $B$ indicate that two came from the same side, including when $n=3$.

The shared link forbids exactly one pair of choices, so $Z=(3-i)(3-j)-1$. Distinct contacts marked at either end number exactly $n+2$. Write $U$ for all five marked, equivalently $n=3$.

| Inward counts up to exchange | $Z$ |
|---|---:|
| 0, 0 | 8 |
| 1, 0 | 5 |
| 1, 1 | 3 |
| 2, 0 | 2 |
| 2, 1 | 1 |

These five rows give the identity
$$
 C=n\ln(8/5)+\binom n2\ln(25/24)+U\ln(144/125)+B\ln(3/2).
$$
The last term needs a direction. The mixed part of the second term needs only a count. Specifically, let $X,W$ be the numbers of **outer** marks on the two sides and $S$ the shared mark. Then $n=X+W+S-2$. Expanding $\binom{n}{2}$ leaves only $XW$ outside the two local tables. Thus two complete local directed tables plus **$E(XW)$ and $\Pr(U)$** give the ceiling. Under the [measured factorization](LOCAL.md#thirteen-local-readings-predict-the-other-eighteen) even these two are predictable locally. The replay checks the factorization and all 18 predictions at each of five settings.

At D2, 31 of the 48 joint cells differ from uniformity at fixed exterior reply. The mean relative entropy is strictly between $9.034837449\cdot10^{-6}$ and $9.034837450\cdot10^{-6}$ nats. The replay bounds the logarithms by rational series. At D1, D47, A47 and F the deficit is exactly zero by the measured census. This is an exact comparison over the implied periods, with no independent-trial inference.

## Controls on what can be omitted

Use the D47 law. Write a row as $(h,k,i_1,i_2,j_1,j_2)$ with centre doors first, then inward bits in the order 96, 0, 35, 37. For a rectangle indexed by $a,b=0,1$ add mass $t(-1)^{a+b}$ to its rows. Both signs of small $t$ are possible by positivity. Consider
$$
 R_0(a,b)=(96,35,0,a,0,b),\qquad
 R_1(a,b)=(38,35,1,a,0,b).
$$
The replay checks the following identities by exact summation. Each perturbation below preserves total mass.

* $R_0$ preserves both local directed tables, all signed path averages and $\Pr(U)$. It raises $E(XW)$ by $t$. The entropy derivative is $\ln(24/25)$.
* $R_1-R_0$ preserves both directed tables, all signed path averages and **every single and pair** mark frequency. It raises $\Pr(U)$ by $t$. The derivative is $\ln(125/144)$.
* Separately move $t$ from $(96,33,0,1,1,0)$ to $(38,35,1,1,0,0)$. All 31 unsigned frequencies stay identical. The derivative is $\ln(2/3)$.

The derivatives follow by summing the change of mass times $\log Z$. These are alternative couplings of legal reports or retrospective reweightings, with no claim that the grant protocol generates them. They test omissions if such changes are admitted. In particular the two mixed readings are separately necessary in this choice of statistics without the factorization. A different instrument could directly report their weighted sum.

Run `python3 -IBS together.py`. The result leaves open which entropy, if any, is the physical one, how to hold **proper** volume fixed and how to measure the area term in [OPH-15](../../../../../REQUIREMENTS.md) without defining it by the entropy to be explained.

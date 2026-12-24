# What fixes the weights of complete records?

[Hinge Votes](README.md) · [Exterior prediction](STOCK.md) · [Reader](stock.py) · [Independent counts](test_stock.py) · [Scorecard](SCORECARD.md)

**For independent fair opening sides, the complete classical journal law uniquely minimizes the weighted relative entropy on the cover below.** This remains true on conditioning on the total launch square. The observer can compute conditional probabilities of the remaining reports without seeing the opening. The reference and ensemble matter. The final law remains open.

## 1 · What is counted

Fix the chart, repair tree, ordinary hand and instruments of the [journal experiment](INTERFACE.md). Write $N,E,V$ for the numbers of homes, sides and corners. A side has opposite signs at its ends. Corner failures have even parity. Holding a settled signing fixed, each even set of failures specifies one opening. Reverse the tree side of each subtree with odd failure parity. Removing the leaves proves uniqueness.

Relative to one settled signing, all others multiply each side by the product of two home signs at its ends. Indeed the ratios multiply to one around each corner and these cycles span the cycles on the sphere. The home signs are unique up to a common reversal. Thus there are $2^{N-1}$ settled signings and $2^{V-1}$ failure masks. Their product is $2^E$ by Euler's identity. Independent fair opening sides make these coordinates uniform and independent. This is a count over all openings. A generator with one 64-bit seed has at most $2^{64}$ outputs. It cannot sample that whole law on Levels 1 and 2, which have 120 and 480 sides. The runs use seeds to choose examples and [controlled preparations](STOCK.md).

The incoming first signs recover the settled signing. Their magnitudes recover the failure mask. A terminal book contains all of these words and determines the opening. A prefix with connected set $B$ of origins reads all signs on sides incident to $B$ and all corner bits in $B^+$, the union of $B$ and its neighbours. Each report contains all three magnitudes of each neighbouring sender. Its diagonal already recovers its own three. The incident graph on $B^+$ is connected. Matching the known signs fixes $|B^+|-1$ independent home signs. Hence each legal prefix has $2^{N-|B^+|}$ extensions of its signing. All other words of that prefix are determined by those first reports by [locality](PATCH_CLOCK.md).

If the [measured total](STOCK.md) is fixed, let $q$ be the remaining budget after subtracting the degrees of the visible marked corners from $Q$. Let $p$ be the parity of their count. With $u,v$ unseen corners of degrees five and six the number of hidden assignments is

$$
F(u,v,q,p)=\sum_{\substack{0\le i\le u,\ 0\le j\le v\\5i+6j=q,\ i+j\equiv p\pmod 2}}\binom ui\binom vj.
$$

Multiply by the sign count above. This counts distinct joint records once because the exterior first reports complete the opening. A proposed new corner's conditional probability of being marked is the ratio of counts with that bit fixed to one and with it still free. A zero denominator rejects the prefix. For instance at $Q=60$ on Level 1 both twelve fivefold marks and ten sixfold marks are possible. Fixing the counts separately would remove allowed answers.

The [tests](test_stock.py) change each opening side in turn and run the actual first delivery. Binary elimination checks the full rank, the separate ranks and the two projected ranks through every version at home zero. A second calculation multiplies one polynomial $1+yx^{d_v}$ per unseen vertex with $y^2=1$ and checks every coefficient. These checks cover the three native charts and selected residual inventories.

## 2a · The weighted patch objective

Take all individual prefix books including the terminal books. Give each weight one, or any strictly positive weight. A feasible family is the restriction of any probability distribution $L$ on the finite set of legal complete records. This set of distributions is convex. A terminal book separates them. All books restrict the same shared first reports on overlaps.

For the reference, give each contact one independent symmetric sign with the opposite answer at its other end. Give each corner one fair bit conditioned on even parity and, when requested, the announced $Q$. This counts each primitive once and treats opposite labels equally before the constraints. The parity follows from the screen and the budget from the first integers. Do **not** condition the reference signs on successful corner checks. Deliver the corresponding raw words on the same chart. The copying, hand and wave rules are deterministic from those words and extend to arbitrary opposite signs. The reference can therefore give weight to records that fail a corner check. Its restrictions are compatible.

Write $T$ for this reference and $U$ for the distribution obtained by running repair on the stated fair ensemble. For a prefix $j$ with $\ell$ distinct incident sides and $r=|B^+|-1$, the reference assigns probability $2^{-\ell}$ to its specified signs. The repaired law assigns $2^{-r}$ to each legal choice. The mark distributions agree exactly. On legal answers $T_j=2^{r-\ell}U_j$. Consequently

$$
\sum_j w_j D(L_j\Vert T_j)
=\ln2\sum_jw_j(\ell_j-r_j)+\sum_j w_jD(L_j\Vert U_j).
$$

The last sum vanishes at $U$. Nonnegativity and the separating terminal book give uniqueness. This supplies the [finite specification](../../../Lean/ObserverPatchHolography/CoreAxioms.lean#L158-L187) for this classical ensemble. With the constraints unchanged, multiply the reference odds of one eligible corner by two. The same proof now selects the tilted mark distribution. With two marks among 150 the chosen probability changes from $2/150$ to $4/152$. The reference cannot be inferred from mere agreement.

## 2b · Completion probabilities and the transition objective

A prefix $b$ with $d_b$ completions gives each legal completion probability $1/d_b$. This follows by the opening count. For a possible full history $x$, let $b_j(x)$ be its prefix. On legal histories the kernel

$$
H_j(x,y)=\frac{U(y)\mathbf 1\{b_j(x)=b_j(y)\}}{U_j(b_j(x))}
$$

is positive on the matching class, zero elsewhere and has unit row sum. It preserves all visible data. It gives the actual conditional distribution of the remaining book to a reader with that prefix. No hidden history is redrawn during settlement. In particular a deterministic transition that keeps a complete history fixed differs from this kernel whenever there is more than one completion.

Here is the relation to the [joint objective](../../../Lean/InformationProjection/GlobalObjective.lean#L356). Normalize the weights to $\alpha_j=w_j/\sum_iw_i$. On pairs $(j,x)$ use the positive normalized law $\pi(j,x)=\alpha_j U(x)$ and the visible datum $(j,b_j(x))$. Its conditional kernel $H$ keeps $j$ and uses $H_j$. Consider any normalized nonnegative law $\rho$ whose visible distribution is $\alpha_jL_j(b)$, and any stochastic transition $P$ preserving that datum. By grouping the first divergence by visible answer,

$$
D(\rho\Vert\pi)+\sum_z\rho(z)D(P_z\Vert H_z)
\ \ge\ \sum_j\alpha_j D(L_j\Vert U_j).
$$

Equality is attained with $P=H$ and $\rho(j,x)=\alpha_jU(x)L_j(b_j(x))/U_j(b_j(x))$. This law has the required visible distribution and the reference conditional probabilities on each class of positive mass. Thus minimizing over completions gives precisely the excess patch objective divided by total weight. The lifted conditional laws can differ across labels. The unique zero uses the one common reference on legal histories and its conditional kernel, as all its rows have positive input mass.

This establishes a prediction rule for partial knowledge. It gives no entropy inequality for the deterministic normalizer, physical heat or quantum update. Written records commute. Nonuniform prices in the [fixed-square example](STOCK.md) alone cannot make that algebra move under modular flow.

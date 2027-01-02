# A second proof by positive matrix completion

The [explicit violation](README.md) proves the conjecture. Here is a second way to see why an upper bound by the causal optimum would fail. It avoids choosing the penalty in that proof. Use the loss identities of [§1](README.md#1-what-tightness-gives), the same two local measurements and the same fine answer labels. The measured spaces have dimensions m and n. Write $P_{ij}=E_i\otimes F_j$ and $L_{ij}=L_{xy}(a,b)$.

## If every process satisfied the inequality

Take arbitrary Hermitian operators $U_i,V_j$ on the two measurement spaces together such that $U_i+V_j\ge0$ for every pair. Neither summand need be positive alone. Set the four unnormalized input sectors at output pair i,j to

```math
\begin{aligned} QQ:\quad & U_i+V_j,\\ QC:\quad & (k I_m-\mathrm{Tr}_B U_i)\otimes |x\rangle\langle x|,\\ CQ:\quad & |y\rangle\langle y|\otimes(\ell I_n-\mathrm{Tr}_A V_j),\\ CC:\quad & 0 . \end{aligned}
```

Choose positive k and $\ell$ large enough for positivity. Each block has trace $C=km+\ell n$. Tracing Bob's input in the part depending on i gives $kI_m$ on Alice's measurement space. Tracing Alice's in the part depending on j gives $\ell I_n$ on Bob's. Every term omits one output. Thus division by C gives a normalized process.

In QC, Bob reports the chosen answer of column minimum zero. This sector contributes

```math
kmS-\sum_i s_x\mathrm{Tr}((E_i\otimes I_n)U_i)
```

to C times the loss. The calculation uses $\sum_y r_{xy}(a)=s_x$ and $\mathrm{Tr} E_i=1$. CQ works in reverse. Adding QQ gives C times the excess loss above S as

```math
\sum_i\mathrm{Tr}(H_i U_i)+\sum_j\mathrm{Tr}(J_j V_j), \quad H_i=\sum_j(L_{ij}-r_{xy}(a))P_{ij},\quad J_j=\sum_i(L_{ij}-c_{xy}(b))P_{ij}.
```

Suppose this expression were always nonnegative. Then there would be positive semidefinite matrices $D_{ij}$ with row sums $H_i$ and column sums $J_j$. Indeed the pairs of row and column sums of positive arrays form a closed convex cone. If sums converge, total traces are bounded. Positivity bounds every matrix in the array, giving a convergent subsequence. If the prescribed pair were outside the cone, strict separation would give a linear functional nonnegative on the cone and negative on this pair. Its Hermitian coefficients $U_i,V_j$ would obey $U_i+V_j\ge0$ by testing a single positive entry at a time. This contradicts the supposition.

## Why completion is impossible

Each $D_{ij}$ is dominated by its row and column sums. Their ranges lie respectively in the ranges of $E_i\otimes I_n$ and $I_m\otimes F_j$. The intersection has rank one. Hence $D_{ij}=d_{ij}P_{ij}$ for a nonnegative scalar.

Test the i row against $I_m\otimes(F_{yb}-F_{yb'})$. The terms at other Bob settings vanish by equal overlap, and the two indicated terms give

```math
d_{xa,yb}-d_{xa,yb'}=L_{xy}(a,b)-L_{xy}(a,b').
```

A column test gives the same equality for changes of a. Thus d minus L is constant in each setting block. The constant is nonnegative at its zero cell. Yet taking the total trace of the row sums gives

```math
\sum_{ij} d_{ij}=\sum_{ij} L_{ij}-mnS<\sum_{ij} L_{ij} .
```

This contradiction proves existence. Both proofs use Yu's necessary facet conditions. No numerical infeasibility judgment is needed.

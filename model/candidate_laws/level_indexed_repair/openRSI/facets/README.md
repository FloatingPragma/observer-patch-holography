# Every nontrivial tight bipartite causal inequality has a finite quantum process violation

**Answer to [Physics Commons PC-091397, issue 13863](https://github.com/OpenRSI-Foundation/physics-commons/issues/13863) · Yes.** Alice and Bob can each use one local instrument per setting. The joint distribution of their reported answers strictly violates the given facet of the convex hull of the two laboratory orders. This holds with any finite, setting-dependent answer counts, including silent settings. The construction uses real rational matrices of polynomial dimension. Every trial contributes to the reported table. No answer is discarded.

[Construction in Python](construct.py) · [Complete matrices on two examples and selected asymmetric blocks](check.py) · [Answer tables for all 1,332 nontrivial facets in the proposal](YU_CHECK.md) · [Second argument by separation](COMPLETION.md)

The theorem concerns the process matrices in the question. It supplies a process and instruments for each inequality. It does not establish a physical implementation of these operations on [level-indexed repair](../../SPEC.md).

## Idea of the proof

Translate the score into a loss. Two simple ordered strategies both attain the causal minimum. In either order the first party answers uniformly over fine labels and the second uses a reply chosen from a zero-loss cell. Grouping four fine labels into three reported answers, for instance, need not give uniform reported probabilities. We construct a process whose answer table contains large multiples of both strategies and a small contribution from the zero-loss cells themselves, with a little uniform noise.

The difficulty is making all output blocks positive while preserving the process trace identities. Different settings use mutually unbiased bases. In a block that labels both settings and both answers, the other settings cancel in the compression onto the corresponding pair of basis vectors. Matrix elements connecting this subspace to its orthogonal complement can remain. The penalty in §4 controls them. We can therefore raise the operator on the orthogonal complement without changing the desired contribution. The two ordered strategies arise from extra local registers that restore the partial traces. Three input sectors contribute the four terms of the answer table in §5. Only the whole process is required to satisfy the normalization identities.

## 1. What tightness gives

Write $X,Y$ for the two nonempty setting sets, and use $a,b$ for answers at $x,y$. Subtract each score coefficient from the maximum for that pair of settings. A nontrivial facet becomes

```math
\sum_{xy}\sum_{ab} L_{xy}(a,b)p(a,b\mid x,y)\ge S,\qquad L\ge0,\quad \min_{ab} L_{xy}(a,b)=0,\quad S>0.
```

Here S is the sum of the maxima minus the original upper bound. Define $r_{xy}(a)=\min_b L_{xy}(a,b)$ and $c_{xy}(b)=\min_a L_{xy}(a,b)$. We use the necessary part of [Huai-Ming Yu's facet characterization, §2](https://github.com/hmyuuu/OP/blob/63abf921fa599d45a8c69017823810c09f0e8b6f/problems/op-0091-tight-bipartite-causal-inequalities/proof.md).

```math
L_{xy}(a,b)=\max\lbrace r_{xy}(a),c_{xy}(b)\rbrace ,\qquad \sum_y r_{xy}(a)=s_x,\qquad \sum_x c_{xy}(b)=t_y,\qquad \sum_x s_x=\sum_y t_y=S .
```

For completeness, in Alice-first order the minimum is $\sum_x\min_a\sum_y r_{xy}(a)$, by choosing Bob's reply conditionally. The same argument holds in reverse. Each order is spanned by its deterministic strategies, since the first answer and the conditional replies can be sampled in advance.

* The causal polytope has full dimension relative to normalized tables. Changing only one second reply produces a difference of cells in a single row of a setting block. The reverse order gives column differences. These span the zero-sum subspace of every block.
* Every cell occurs in some saturating deterministic strategy. Otherwise the facet lies in the hyperplane where that probability vanishes. By full dimension and codimension one, the two supporting affine forms would coincide up to a positive factor on normalized tables. This would merely impose positivity, contradicting $S>0$. A cell in a one-cell block already occurs with certainty.
* A cell at saturation must realize the minimum in its row or column. This gives the maximum formula. Both orders must attain S. Otherwise every cell would be a minimum in one direction, allowing the opposite order to attain zero.
* For a positive row minimum, take a column of minimum zero in the same block. Their intersection can occur at saturation only with Alice first. Thus that Alice answer minimizes the sum of its row minima. An answer with all row minima zero already minimizes that sum. This proves the equal sums for every answer. Interchange parties for the column sums.

Choose a zero cell $(a_{xy}^{\ast},b_{xy}^{\ast})$ in each block. The maximum formula gives $L_{xy}(a,b_{xy}^{\ast})=r_{xy}(a)$ for every a and $L_{xy}(a_{xy}^{\ast},b)=c_{xy}(b)$ for every b. This is why the two ordered strategies work even when an answer incurs losses at several settings.

## 2. The two local measurements

Choose the least power of two $q\ge2$ such that $q+1\ge|X|$ and $m=q^2$ is at least the largest Alice answer count. Pad each Alice setting to m fine answers by copying existing answers, assigning index a to its remainder modulo the original count. Do the same independently on Bob's side with n fine answers. Pull back L to the copies. The identities in §1 persist and the copies can be grouped at readout. Use the original index for each chosen zero answer. We now work with fine labels $i=(x,a)$ and $j=(y,b)$.

Use rank-one projectors $E_i$ in dimension m and $F_j$ in dimension n. Each setting gives an orthonormal basis. For distinct settings require

```math
E_{xa} E_{x'a'} E_{xa} = E_{xa}/m,\qquad F_{yb} F_{y'b'} F_{yb}=F_{yb}/n.
```

**Explicit bases.** Take the coordinate basis and q other bases on Alice's side. Identify each of u and v with a binary vector representing a member of the field of q elements. For field element z and a binary vector a of twice the length of a field coordinate, take the column

```math
e_{z,a}(u,v)=q^{-1}(-1)^{(zu)\cdot v+a\cdot(u,v)}.
```

Here $zu$ is field multiplication and dots are binary dot products. For fixed z, character orthogonality gives an orthonormal basis. Between distinct z and $z'$ the sum over v vanishes except at the unique u solving $(z+z')u$ equal to the v part of the difference of the two labels. The absolute overlap is $q/q^2=1/q$, also the overlap with a coordinate vector. Assign one basis per setting. The replay represents the field by reduction modulo an irreducible binary polynomial. The same construction works for Bob.

**Registers and instruments.** Alice's input is the orthogonal sum of the m-dimensional measurement space and a space with basis indexed by Y. Bob uses n and X. Their output registers have basis vectors labelled i and j. In the Choi convention of the question the fine instruments are

```math
M_{a\mid x}=\left(E_i\oplus\sum_y [a=a_{xy}^{\ast}]|y\rangle\langle y|\right)\otimes |i\rangle\langle i|,\qquad N_{b\mid y}=\left(F_j\oplus\sum_x [b=b_{xy}^{\ast}]|x\rangle\langle x|\right)\otimes |j\rangle\langle j|.
```

Brackets are indicators. Both instruments are positive and summing over answers and tracing out the output gives identity. The auxiliary labels are inputs from the process. Neither laboratory needs a separate feed of the other setting. The outgoing register can carry both the local setting and fine answer. Only the grouped answer enters the score. For a silent setting sum all its fine Choi operators into one.

## 3. The process

Let $U=\sum_{xyab}L_{xy}(a,b)/(mn)$ on the padded table. The uniform table is causal and $L\le r+c$, so $S\le U\le 2S$. Set

```math
\delta=S/(2U),\quad H=|X|(m-1)+m|Y|(n-1),\quad K=H+H^2/\delta,\quad Z=1+\delta+2K .
```

The centered operators on the two measurement spaces are

```math
R_i=m\sum_{y'}[a=a_{xy'}^{\ast}]\left(n F_{y'b_{xy'}^{\ast}}-I_n\right),\qquad T_j=\sum_{x'}\left(m E_{x'a_{x'y}^{\ast}}-I_m\right).
```

Both have trace zero. The process is diagonal in the **output** registers. Write its block at i,j in input order Alice, Bob, with Q for the measurement space and C for the auxiliary space. Divide **every** entry in the following list by Z. All off-diagonal sector blocks vanish.

```math
\begin{aligned} QQ:\quad &\big[(1+\delta)I+I_m\otimes R_i+T_j\otimes I_n +K((I_m-E_i)\otimes I_n+I_m\otimes(I_n-F_j))\big]/(mn),\\ QC:\quad & (K/m) E_i\otimes |x\rangle\langle x|,\\ CQ:\quad & (K/n) |y\rangle\langle y|\otimes F_j,\\ CC:\quad &0. \end{aligned}
```

## 4. Why this is a valid process

**Positivity on every output block.** The only sector to check is QQ. Put $P=E_i\otimes F_j$ and $B=I_m\otimes R_i+T_j\otimes I_n$. The operator norm of B is at most H by the triangle inequality. On P the terms from different settings vanish by §2. Writing $u=[a=a_{xy}^{\ast}]$, $v=[b=b_{xy}^{\ast}]$, we have

```math
PBP=(mu(nv-1)+mu-1)P=(mnuv-1)P .
```

Hence the compression of the QQ numerator is $(\delta+mnuv)P$. The two projection penalties sum to at least $K(I-P)$ and annihilate P. For a vector with component lengths h on P and k on its orthogonal complement, the full quadratic form of the numerator, including both cross terms, is at least

```math
\delta h^2-2Hhk+(K-H)k^2=(\sqrt\delta h-Hk/\sqrt\delta)^2\ge0 .
```

The bound drops the nonnegative contributions $mnuv\,h^2$ and $(1+\delta)k^2$. It works even for pairs of outgoing labels with zero target weight.

**Trace and normalization.** Before division by Z, every block has trace $1+\delta+K(1-1/m+1-1/n)+K/m+K/n=Z$. Thus the full trace is the product of the output dimensions.

Every summand depends on at most one output. For the part depending on i, tracing Bob's input kills the centered operator $R_i$ and combines the two remaining terms on Alice's Q space as

```math
(K/m)(I_m-E_i)+(K/m)E_i=(K/m)I_m .
```

It gives zero on her C space. Thus after tracing both Bob wires no dependence on Alice's output remains. The corresponding calculation with $T_j$ gives $(K/n)I_n$ on Bob's Q space. Since every term omits at least one output, the final inclusion-exclusion identity holds term by term. In the proposal's trace-and-replace notation these are exactly

```math
{}_{B_I B_O}W={}_{A_O B_I B_O}W,\qquad {}_{A_I A_O}W={}_{B_O A_I A_O}W,\qquad W={}_{A_O}W+{}_{B_O}W-{}_{A_O B_O}W .
```

## 5. What Alice and Bob record

Trace the two Choi operators against the process. In the QQ sector use the rank-one compression from §4. In QC the fine reply b is fixed by the flag x. In CQ the fine reply a is fixed by y. Adding all sectors gives

```math
p(a,b\mid x,y)=\frac{uv+\delta/(mn)+(K/m)v+(K/n)u}{Z}.
```

This sums to one separately for every setting pair. The first term in the numerator costs zero and the second costs $\delta U$. The third costs $KS$ because Alice's fine answers are uniform there and $b_{xy}^{\ast}$ realizes every row minimum. The fourth costs $KS$ by the column argument. Grouping fine answers keeps the expected loss unchanged. Consequently

```math
S-\sum_{xyab} L_{xy}(a,b)p(a,b\mid x,y) =\frac{S(1+\delta)-\delta U}{Z} =\frac{S(1/2+\delta)}{Z}>0 .
```

This is the excess over the original **upper** score bound. The construction covers every nontrivial facet in the question. It also works whenever the necessary identities in §1 hold with S positive. Arbitrary inequalities may lack those identities.

**Dimensions and precision.** In wire order the dimensions are $(m+|Y|,m|X|,n+|X|,n|Y|)$. The chosen m is at most four times the maximum of one, the largest Alice answer count and the square of the number of Alice settings. The corresponding bound holds for n. Even for real loss coefficients one may use the constant $\delta=1/2$ and recompute K. Since $U\le 2S$, the margin is then at least $S/(4K+3)$, and all operator entries are rational. The replay uses the displayed choice $S/(2U)$ on rational instances.

A total variation error $\epsilon_{xy}$ in a reported table costs at most $\epsilon_{xy}\max_{ab} L_{xy}(a,b)$. A simultaneous bound with sum below the margin still excludes every setting-independent lottery over laboratory orders. Samples require a justified sampling model. A process violation here is a statement about the joint conditional distributions in the question. It does not identify a background time order or demonstrate a laboratory implementation.

## 6. Reproducing the result

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13863) already gives qubit violations for the answer tables of all 1,332 nontrivial facets in its fourteen scenarios. [Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/13894) gives the facet test underlying §1. [Cao](https://github.com/OpenRSI-Foundation/physics-commons/issues/16544) constructs violations for weighted menus and studies more general losses. See also our [earlier menu construction](../menus/README.md). Our contribution is a construction and proof for every nontrivial facet. The compression in §4 selects a zero cell in each block and the two flags realize the full row and column minima without a matching hypothesis. The [second proof](COMPLETION.md) shares §1, the bases, the instruments and the flags.

From this directory run **python3 -IBS check.py**. For the two examples below the [reader](check.py) checks the input projectors, normalized instruments, positive semidefiniteness of every process block by rational elimination, trace, all three process identities, each fine probability by contraction and each reported probability after grouping. Removing both the penalty and its flag contributions fails positivity on each example.

| Settings per side | Answers by setting | Bound S | Expected loss | Strict improvement |
|---|---|---:|---:|---:|
| 3 | 2,1,1 | 1 | 65162/65165 | 3/65165 |
| 3 | 3,3,3 | 6 | 522744/87131 | 42/87131 |

Each has wire dimensions 7,12,7,12 and 144 diagonal output blocks of size 49. The first is the two-silent-settings example from the proposal in loss coordinates. Exchange Alice's binary answer labels. In the proposal's notation the score $a_1-a_2-b_1+b_2$ then equals two minus our loss. Here it reaches $1+3/65165$ at bound one. The proposal reports $\sqrt{2}$ with qubits. The general construction proves existence and its margin scales as $S\delta/H^2$ for large H. At the active setting each answer pays on one of the two opposite silent settings. In the second, a cyclic example following [Yu §7](https://github.com/hmyuuu/OP/blob/63abf921fa599d45a8c69017823810c09f0e8b6f/problems/op-0091-tight-bipartite-causal-inequalities/proof.md), each answer pays on **two** remote settings. For indices modulo three use

```math
L_{xy}(a,b)=\max\lbrace [(y+x-a)\bmod 3<2],[(x-y-b)\bmod 3<2]\rbrace .
```

Here each block has one zero cell. Each first answer pays in exactly two of the three blocks. In Yu's facet test the positive minima in each block are tied. Equality of all two-term sums fixes a single common value along every row of blocks and every column, leaving one degree of freedom. This is a facet.

The reader also checks the bases for q equal to 2, 4 and 8. For a binary guessing game with two extra silent settings on one side it tests both orientations, $(m,n)=(16,4)$ and $(4,16)$. It checks all instrument flags and compares every entry of six selected output blocks out of 512 per orientation with §3. It also checks positivity, trace and the fine probability by contraction on those blocks. The five-setting cyclic example checks only the loss formula.

**Use a supplied inequality.** With this directory on the Python path import [construct.py](construct.py). Use zero-based indices and exact integer or rational coefficients.

```python
from construct import from_score

w = from_score(coefficients, beta)   # coefficients[x][y][a][b], upper bound beta
print(w.dimensions, w.S - w.loss_value())
print(w.table(0, 0))                 # reported joint probabilities
alice = w.choi(0, 0, 0)              # Alice, setting 0, answer 0
bob = w.choi(1, 0, 0)
block = w.block(0, 0, 0, 0)          # output labels (0,0) and (0,0)
```

The Choi dictionaries give the input matrices for the indicated diagonal output positions. Missing and off-diagonal blocks are zero. Large matrices need only be requested one block at a time. The constructor checks the sufficient loss identities and bound. Facet certification is separate. Run **python3 -IBS check_yu.py** for the [offline comparison](YU_CHECK.md) of grouped answer tables and scores on the proposal's complete small enumeration.

**Sparse scores.** The command line also accepts the proposal verifier's JSON input. Use integer coefficients or quote fractions. Indices start at zero. [silent.json](silent.json) gives the first example with score equal to minus loss and bound −1.

```sh
python3 -IBS construct.py silent.json
python3 -IBS construct.py silent.json --table 0 1
python3 -IBS construct.py silent.json --block 0 1 1 0
python3 -IBS construct.py silent.json --choi 0 1 0
```

The first command recomputes the sparse score directly and returns the margin 3/65165. The remaining commands return a reported table, a process block at two fine output indices and the terms of Alice's one reported answer at setting 1. Matrix entries are exact rational strings.

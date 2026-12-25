# Which question can a reader recover?

Janus Balance is an experimental law. The final law remains open.
[Experiment](README.md) · [Plan](PLAN.md) · [Exact tests](test_balance.py)

Fix a fresh input at a responding home. A colleague can repeat the preparation and request different comparisons. The input labels are the twelve native directions. An unlabelled mixture hides which label was used on a particular trial. The observations are shared replies, including both signs. The claims below concern their probabilities. They assume stable mixtures across settings, fresh private randomness, a fixed apparatus and no side channel for the input. They concern one use of one input.

## 2a · Erasing one question selects the sharp law

Use the [Janus symmetric family](../janus/MEASUREMENTS.md#which-pole-weights-work). The two poles of the requested axis together have probability $h$. Each other axis has probability $(1-h)/5$. The two orientations are equally likely. A sharp reply compares the input and the request to that private pole and reports both signs. Their product is the contrast on that trial.

Take representatives $u_i$ in port order $(0,1,4,5,8,9)$. Let $U$ have rows $u_i^\top$. The six by six sign table is $S=I+C$ with zero diagonal in $C$. Counting common signs gives $C^2=5I$. With $g=1/\sqrt5$ the native Gram table is $G=UU^\top=I+gC$. Thus $G^2=2G$, $U^\top U=2I$ and $G$ has rank three.

For a signed input bias $t_i=\Pr(+u_i)-\Pr(-u_i)$ the vector of mean products is

$$
y=M t,\qquad M=I+c C,\qquad c=h+(1-h)/5.
$$

Indeed, for two distinct axes the aligned term contributes their sign times $h$. The five others have sign sum equal to that same sign by $C^2=5I$. Each of the two ways of writing a given product is equally likely. Therefore these six numbers specify all six sharp reply distributions. Any $t$ with $\sum_i|t_i|\le1$ is possible by splitting the unused probability equally on opposite inputs.

**Requirement.** If one specified sharp request is unavailable, the other five reply distributions must determine its distribution for every mixture. Allow even a nonlinear decoder. Apply this criterion before choosing $h$.

For a lost request $j$, prepare the two opposite biases

$$
t_\pm=\pm (I-cC)e_j/(1+5c).
$$

Both have unit absolute sum. All five visible contrasts vanish in both cases. The hidden one is $\pm(1-5c^2)/(1+5c)$. Under uniform poles it is $\pm1/6$. Recovery therefore forces $c=g$ and

$$
h=(\sqrt5-1)/4.
$$

Conversely this choice gives $M=G$ and $Gy=2y$. The missing response is $y_j=g\sum_{k\ne j}C_{jk}y_k$. This determines the geometric Janus weights from symmetry and erasure recovery, without a prior bound on dimension. Choosing to require recovery is a design decision. Neither statement establishes that an arbitrary repair law must make detector distributions redundant.

**How many losses?** The possible contrasts span $W=\operatorname{im}U$. Any three rows indexed by $K$ have Gram determinant $1-3g^2\pm2g^3>0$. Hence

$$
y=G_{:,K}G_{K,K}^{-1} y_K .
$$

Every surviving triple suffices. For any two surviving directions take a third and subtract its orthogonal projection on their span. Its three signed coefficients, divided by their absolute sum, give an allowed mixture bias. That bias and its opposite agree on the two survivors and nowhere else. Thus the real linear code has length six, dimension three and minimum Hamming distance four. The physical subset has the same minimum distance. It can correct $e$ arbitrary wrong values and $s$ erasures when $2e+s<4$, by uniqueness of the possible vector. Splitting the four differences between two vectors gives ambiguity at the boundary. [Exact tests](test_erasure.py) check every triple and every surviving pair.

This is classical error correction of expectation values. Each word describes six repeated experiments. It gives no recovery guarantee for a single outcome or an unmeasured quantum state. The components of $r=U^\top t$ are coordinates for the preparation statistics, with $y=Ur$. These three coordinates carry no spatial interpretation.

## 2a · Six comparisons determine the full bound

Now fix the sharp responses just derived. Each sharp reply leaves the signed requested direction as the next input. Consider one outcome of any detector, initially an arbitrary table of twelve numbers in $[0,1]$. Write

$$
F(\pm u_k)=m_k\pm v_k.
$$

Let $D_i F$ mean asking the sharp question on axis $i$ first, then using the detector and grouping over the intervening answers. The sharp table and reset alone give

$$
(D_i F)(\pm u_k)=m_i\pm G_{ki}v_i .
$$

**Requirement.** For each of the six axes offer a second setting with the same answer names. The equal mixture of the starting and second settings must have the grouped probabilities just described. Require this again after every finite sequence of changes. All protocols keep the earlier pages. The comparison only equates the specified grouped events. The full protocols are distinguishable.

The new table must be $T_i F=2D_i F-F$. Each change squares to the identity since $D_i^2=D_i$. No continuous rotation or linearity of the detector in its input has been assumed.

**Claim.** All these tables are bounded between zero and one exactly when

$$
F(p)=a+p\cdot b,\qquad |b|\le\min(a,1-a).
$$

1. On the even part the change sends $m$ to $2m_i\mathbf1-m$. Applying changes $i$ then $j$ translates it by $2(m_i-m_j)\mathbf1$. Bounded iteration forces every $m_i$ equal to a single $a$.
2. On the odd part the change is $-B_i$ with $B_i=I-2G e_i e_i^\top$. Ignoring a common sign for each word preserves boundedness. The maps $B_i$ preserve the affine space $v+W$ and act there by isometries. Indeed, differences $Ub$ go to $U(b-2u_i(u_i\cdot b))$ and $U$ scales lengths by $\sqrt2$. The bounded orbit in this space has a unique smallest enclosing ball. A centre exists by continuity and growth at infinity. Two distinct centres of the same minimal radius would give a smaller radius at their midpoint by the parallelogram identity. Each involution preserves the whole orbit, so fixes the centre. Fixing $B_i$ forces coordinate $i$ of the centre to vanish. Thus $0\in v+W$ and $v=Ub$.
3. On $b$ the original changes are now half turns about the six axes. Any two distinct ones compose to a rotation about their common normal with cosine $2g^2-1=-3/5$. It has infinite order. Otherwise twice this cosine would be a rational algebraic integer, hence an integer, since it is a root of unity plus its inverse. Powers are dense in that circle. Indeed, partitioning a circle into arbitrarily small equal arcs gives two powers in the same arc, hence arbitrarily small nonzero steps, whose multiples approach every angle.
4. Choose three independent native directions. Their three pairwise cross products span space. The compact closure of the orbit of $b$ is invariant under every angle about each of these three normals. Maximize the dot product with $u_0$ on this closure. At a maximizer $x$, the three angular derivatives give $n\cdot(x\times u_0)=0$ for the three normals $n$. Thus $x$ is parallel to $u_0$. For nonzero $b$ the negative extreme cannot be the maximum, since a rotation about a nonparallel normal changes it. The maximum is $|b|$. Both opposite preparations must give probabilities in $[0,1]$ in this limit, which proves the bound. Conversely the bound survives every turn.

In particular any table outside the claimed set fails on a **finite** word. If all finite words passed, continuity would also bound their closure. No fixed finite word list certifies the general statement. The [three explicit counterexamples](compare.json) each fail in one change.

## 1 · One private switch implements the converse

For a menu with probabilities $a_l+p\cdot b_l$ the exhaustive outcomes satisfy $\sum a_l=1$, $\sum b_l=0$ and $|b_l|\le a_l$. Index outlets by $l$ and axes by $k$. A single private comparison uses the input only through $\xi=\operatorname{sign}(p\cdot u_k)$. Let $r_{lk}\pm d_{lk}$ be the unconditional masses routed to label $l$ on the two possible sides of axis $k$. Nonnegative routing requires

$$
\sum_k r_{lk}=a_l,\qquad r_{lk}\ge|d_{lk}|,\qquad \sum_l d_{lk}=0.
$$

The resulting odd part is $S d_l$ where $d_l$ denotes the column of six currents for label $l$. The sign matrix is invertible and acts on $W$ by $H=1+\sqrt5$. The unique currents are therefore $d_l=U b_l/H$. They sum to zero. There is enough load because

$$
\sum_k |u_k\cdot b|\le |b|\max_{s\in\{-1,1\}^6}|U^\top s|= H |b|.
$$

The [64 signs](test_balance.py) give maximum squared length $6+10g=H^2$. Equivalently $s^\top Cs$ is twice a sum of fifteen signs, bounded above by $6\sqrt5$ and congruent to two modulo four. Thus it is at most ten, attained by any column of $S$.

Split the spare load uniformly, $r_{lk}=|d_{lk}|+(a_l-\sum_j|d_{lj}|)/6$. Draw $k$ with mass $m_k=\sum_l r_{lk}$, skipping zero mass. Before reading the input, draw a label for each possible side independently with probabilities $(r_{lk}\pm d_{lk})/m_k$. Use the matching label. This works even when no sharp question can precede the experiment. No sample is rejected after seeing the input.

Each outlet has a different native tag $(q,w)$. The sign pulses are $x=\epsilon\xi$ and $y=wx$, with $\epsilon$ an independent fair orientation. The peer returns $xy$. The next direction is $wq$. On sharp settings $a=1/2$ and $b=\pm q/2$, there is no spare load and the selected sign product is the original Janus comparison. On a general setting the second sign encodes the outlet. This changes the apparatus. A release must expose neither the private axis nor the unused label.

The [compiler](menu.py) checks $Gd_l=2d_l$ and $H^2\sum_k d_{lk}^2\le2a_l^2$ in addition to the switch constraints. These are precisely the derived span and length tests. On the fixed chart alone, arbitrary raw switch tables only need currents $S^{-1}v$, constant even parts, sufficient load and cancellation. The [native control](proof.py) passes even the span test but fails the length test. The changed currents $d'_{lk}=2G_{ki}d_{li}-d_{lk}$ implement the required changes with unchanged tags. They preserve all the bounds.

## 2b · The event algebra on a fresh input

Write $\sigma$ for the three Pauli matrices. Only now represent an event by $E=aI+b\cdot\sigma$. Its eigenvalues $a\pm|b|$ lie in $[0,1]$ exactly under the derived bounds. On input mixture $r$, the measured probability is $\operatorname{Tr}[(I+r\cdot\sigma)E/2]$. Opposite native inputs determine $a$, and three independent differences determine $b$.

The [weights theorem](../../../extra/machine_checked_finite_event_algebras.tex#L338-L374) asks two questions.

* **O1.** Each public orientation sublabel has half the outlet effect. A fixed independent choice of peer or question multiplies effects by its selection probability. The active input at this home is replaced by the signed outlet. No other home has read that private input. Given the public reply and choices, the remaining records depend only on public information, other independent preparations and fresh draws. Thus every continuation splits effects by input-independent probabilities. Grouping and randomization add effects. With the surroundings fixed, equal effects always have equal probabilities. This argument excludes side records correlated with the input. Changing all homes together in the surveys tests replicated single replies. It does not turn a whole book of repeated preparations into one qubit.
* **O2.** For any effects $E,F$ with $E+F\le I$, compile the three rows for $E,F,I-E-F$ on three distinct tags. The first two events are disjoint including both sign encodings each. Three tags fit the 24 available. Zero effects use impossible outcomes. Any single comparison with at most 24 labels works the same way. Larger output alphabets need an additional encoding and are unnecessary for O2.

With arbitrary real settings and the stated private randomness, this supplies both premises for one fresh input. It predicts the probabilities of the given detector class. The compatible preparation vectors here are confined to the convex hull of the native directions. The apparatus does not prepare every qubit state. The signed reset generally differs from a Lüders instrument for an unsharp effect. No tensor product, entanglement or field dynamics follow.

**What is exact in the executable?** The [sampler](exact.py) uses coefficients in $K=\mathbb Q(\sqrt5)$ and refines a dyadic interval until it lies within one bin. This terminates almost surely under fair independent bits. Seeded books are repeatable examples. They do not prove that the generator supplies ideal randomness. Compilable effects have $a\in K$, $Ub\in K^6$. Three such rows give exact O2 on this domain. A finite list of books cannot establish O2 for real effects.

There is also a uniqueness result on the smaller domain. Represent any Hermitian matrix by coordinates $(a,Ub)$, initially over $K$. Suppose a normalized event weight respects O1 and disjoint addition on the compilable questions. Then its value $w$ on effects adds whenever their sum is an effect, by the three-outlet construction. On positive matrices define $L(A)=n w(A/n)$ for a sufficiently large integer $n$. Subdividing into $nm$ equal pieces shows independence of the denominator. The same choice for two matrices and their sum gives additivity. Differences give a well-defined positive rational-linear functional on the whole coordinate domain, since a large integer multiple of $I$ shifts any matrix to a positive one. For every rational $t>\lVert A\rVert$ in operator norm, $-tI\le A\le tI$, hence $|L(A)|\le\lVert A\rVert$. The domain is dense because $G/2$ projects onto $W$ and has entries in $K$. The unique continuous extension is real linear, normalized and positive (approximate positive matrices from the interior). Thus $L(aI+b\cdot\sigma)=a+r\cdot b$ with $|r|\le1$ by positivity on all rank-one projectors. This proves uniqueness of a trace extension. It does not implement a continuum of physical settings.

## 1 · What the entropy choice fixes

Given both side distributions at one axis, their independent coupling uniquely maximizes joint entropy. The loss of entropy of any alternative coupling is the relative entropy to the product. Splitting a specified spare load uniformly also maximizes the entropy of its axis conditional on that neutral route. These optimize two supplied choices separately. They do not establish A3 on arbitrary observation covers.

For a restricted journal version, fix all starts, questions, peers and the coverage protocol. Use complete author prefixes as views, including a full journal, with positive weights. A view includes the public reply at each selected service and deterministic copies of just those replies. As in the [Janus reference test](../janus/MEASUREMENTS.md#a3-on-complete-journals), let the reference draw the same two pulses but return a fair independent sign on the selected port and use it for the reset. On every legal history in a view with $m$ distinct replies this reference assigns exactly $2^{-m}$ times the law's probability. Indeed, unobserved author suffixes sum to one and each prefix uses its own earlier reset. On legal prefixes each correct return costs one fair bit. Hence the weighted sum of relative entropies to the reference equals the weighted sum to the law plus a fixed weighted count times $\log 2$. The full view forces the unique minimizing distribution on public records. This is conditional on the specified reference, cover, legal support and preparations. It gives no independent origin for the switch distributions.

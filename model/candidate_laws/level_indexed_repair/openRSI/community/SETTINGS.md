# How much does an extra choice of setting buy at a relay?

**2a · [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/) · Conditional result on trial records.** Alice and Charlie each have four settings. Bob has one joint measurement. At **one successful report in three** independent classical sources can reproduce every entry of the ideal table below. Above one in three they cannot. At one in two, **every** restriction to two settings on each side still admits independent classical sources.

This extends the [two-setting star test](STAR.md) in a different direction. Keep two sources and increase the number of settings. The critical success rate can be arbitrarily small, with a table that has an ordinary shared-randomness model even at perfect detection. We give an error test, an implementation with fewer than $4d$ settings per side for rate $1/d$ and a separate [sharp noise threshold for four settings](FOUR.md).

Assign trial numbers before selection. Settings are chosen independently of each other and the sources. Alice and Charlie record signs $A,C$. Bob reports a label b or a distinct failure. Keep every attempt. The target relay erases independently. A classical rival may select successes after seeing both source variables. No signal is allowed between laboratories during a trial. Each observer identifies choices and reports by local records. Trial numbers supply no synchronization or elapsed time. Spacelike separation, freedom of choice, treatment of missing outer detections and physical independence of sources must be checked in a real experiment.

## The target and the threshold

Fix $d\ge2$ and positive weights $w_i$ summing to one. Settings x and z range independently over the sign rows of length d with first coordinate $+1$. Bob succeeds with probability $\eta$. On success he reports a sign vector b drawn uniformly from a set B. We use either all sign vectors, or for odd d the parity class specified below. Each coordinate is fair. The complete table is

```math
P(A,b,C\mid x,z)=\frac{\eta}{4|B|}\left(1+AC\sum_i w_i b_i x_i z_i\right),\qquad
 P(A,\varnothing,C\mid x,z)=\frac{1-\eta}{4}.
```

Thus both outer signs are fair even given each report. In the terminology of [Branciard et al.](https://arxiv.org/abs/1112.4502), the classical model with independent sources is bilocal.

**Theorem.** This table is bilocal exactly when

```math
\eta\le\eta_\ast =\frac{1}{(\sum_i\sqrt{w_i})^2}.
```

The obstruction already holds for the label frequencies and the products of the two signs. Equal weights give $1/d$. Weights $(1,4,9)/14$ give $7/18$.

**Necessity from measured products.** Average uniformly over settings. Put

```math
H_i=\mathbb E[1_{\rm success}\, b_i A C x_i z_i],\qquad
 D=\eta-\sum_i H_i .
```

Failure contributes zero. Orthogonality of the setting columns gives $H_i=\eta w_i$ and $D=0$.

In a bilocal account include the outer random coins in the respective source variables. On each draw the response functions are signs $f(x),g(z)$. Put $a_i=\mathbb E_x[x_i f(x)]$, $c_i=\mathbb E_z[z_i g(z)]$. The columns are orthonormal for the uniform measure, so $\Vert a\Vert ,\Vert c\Vert \le1$. For every successful hidden draw including the relay coin,

```math
S=\sum_i b_i a_i c_i\le1 .
```

The mean of $1_{\rm success}(1-S)$ equals D. Thus on almost every success $S=1$, forcing both norms to equal one and $c_i=b_i a_i$. In particular $f(x)=\sum_i a_i x_i$. Squaring gives the constant one. The functions $x_ix_j$ for $i<j$ are distinct nonconstant orthogonal characters, so $a_i a_j=0$ for every pair. Hence f is a signed coordinate, and g uses **that same coordinate**. This argument relies on settings being independent of the joint hidden draw. It permits dependence between source variables after selection.

Let $p_i,q_i$ be the probabilities before selection of using coordinate i on each side, with either sign. Their sums are at most one. The mass of successes of type i is $H_i$, so independence gives

```math
\eta w_i\le p_iq_i,\qquad \sqrt\eta\sum_i\sqrt{w_i}\le\sum_i\sqrt{p_iq_i}\le1 .
```

**Attainment and control.** Each source independently chooses coordinate i with probability proportional to $\sqrt{w_i}$ and an independent fair sign. Each wing returns its sign times its chosen coordinate of the setting. Bob succeeds if the coordinates agree. On a match at i choose b uniformly among labels with $b_i$ equal to the product of the two source signs. The match probability is $\eta_\ast$, and given a match the coordinate distribution is w, independent of the uniform b. Unequal coordinates give fair independent outer signs. Independent thinning of successes gives all smaller rates, with the same fair failure table. If shared randomness is allowed, agree on i with distribution w in advance and use the same sign rule. This works up to rate one.

## Two quantum sources attaining the target

Use one maximally entangled pair per source in dimension $2^r$ for $r=\lfloor d/2\rfloor$. For the first $2r$ generators take Pauli strings with Z on the first $j-1$ qubits, X or Y on qubit j and identity afterwards, $1\le j\le r$. For odd d add the string of r copies of Z. Call these $\Gamma_i$. They are Hermitian, square to identity and anticommute in distinct pairs. Alice measures $(\sum_i\sqrt{w_i}x_i\Gamma_i)^T$ and Charlie uses z. Each is a sign observable.

Bob jointly measures the commuting $\Gamma_i\otimes\Gamma_i$. Any nonempty proper product of distinct generators has trace zero. Conjugate by a member for an even product and by a nonmember for an odd product. The same proof works for the full even product. For odd d the full product in the indicated X,Y order is $i^r I$. Expanding the joint projections therefore gives uniform b on all labels for even d and on $\prod_i b_i=(-1)^r$ for odd d. In particular d = 3 uses two qubit pairs and the four Bell labels.

The maximally entangled pair identity transfers a transposed outer observable to Bob's half without the transpose. In a joint eigenspace each product with matching indices has expectation $b_i$. For distinct indices conjugation by $\Gamma_i\otimes\Gamma_i$ changes the sign of $\Gamma_i\otimes\Gamma_j$. Conjugation by a different generator pair also kills each single-wing moment. This gives exactly the stated table after independent erasure. For odd d one can restore all labels with a fair sign shared only by Alice and Bob via the first source. Multiply Alice's answer and the entire b by it.

**Why the whole comparison matters.** The target is unbiased, has a quantum realization and admits a shared-randomness model. By [Theorem 4 for two sources](STAR.md), every pair of settings at Alice and pair at Charlie have a bilocal model whenever $\eta\le1/2$. For equal weights with $d>2$ and $1/d<\eta\le1/2$, these models cannot all be restrictions of one bilocal model. Each restriction uses the same relay labels, including failure.

**In fact one wing with two settings suffices for this classical explanation.** Keep every setting on Charlie's side. Group the coordinates by their columns on Alice's restricted menu, identifying columns that differ only by an overall sign. Let $W_j$ be the sum of the weights in class j. Both sources independently draw a class with probabilities proportional to $\sqrt{W_j}$. Alice gets a representative column of her class and a fair sign. Charlie gets coordinate i within his class j with probability $w_i/W_j$ and an independent fair sign. Both return the corresponding signed entry. On equal classes Bob knows the sign relating Alice's representative to column i. Include that sign in the product used to fix $b_i$, then choose uniformly as before. On a match the coordinate has distribution w. The achievable rate is $1/(\sum_j\sqrt{W_j})^2$. With two settings at Alice there are at most two classes, so the rate is at least $1/2$. Thinning gives any lower rate. This construction makes no optimality claim on the restricted menus.

## Fewer settings for the exact test

For the proof it suffices that both setting matrices have orthonormal columns under uniform sampling and that every sign in the column span on Alice's side is a signed column. Indeed $c_i=b_i a_i$ then forces Charlie's coordinate too. The attainment and the quantum calculation hold on any subset of rows.

Let m be the smallest power of two at least d. Build a sign matrix by $U_1=[1]$ and

```math
U_{2k}=\begin{pmatrix}U_k&U_k\\-U_k^T&U_k^T\end{pmatrix}.
```

Multiplication gives $U_m U_m^T=mI$ and $U_m+U_m^T=2I$. Give Charlie the first d columns of $U_m$. Give Alice those columns from the stack of $U_m$ and $U_m-2I=-U_m^T$. In each matrix normalize each row by its first sign. Orthogonality is unchanged. A repeated row can be sampled with its multiplicity.

Undo the row signs on Alice's response. If it is in the span with unit coefficient vector a, the first d paired rows differ in their responses by $2a_i$ at pair i. This is zero or $\pm2$. Hence only one coefficient is nonzero. This proves the threshold with $2m<4d$ and $m<2d$ labeled choices.

## A test that tolerates errors

Return to the full sign rows. The following population inequality works without assuming a visibility model, conditional fairness or exact target probabilities. Put $K=4+\sqrt5$. For any nonnegative reference numbers $t_i$ a bilocal model must satisfy

```math
\sum_i\min(t_i,H_i) \ \le\ \sqrt{\max_i t_i}+K D .
```

In particular for $t_i=\eta/d$ and $H_i=\eta V/d$ this requires

```math
\eta[1-(5+\sqrt5)(1-V)]\le\sqrt{\eta/d}.
```

This is a sufficient test for exclusion when violated. For $d=3$ the [four-setting test](FOUR.md) is sharper.

**Proof.** Extend f oddly to the entire sign cube. This preserves the first coefficients a. Set $L=a\cdot x$, $s=\sum_i a_i^2$ and $Q=L^2-s$. Use the uniform cube norm. Then $\Vert f-L\Vert_{2}^2=1-s$ and

```math
\Vert Q\Vert_{2}^2=\mathbb E[Q(L-f)(L+f)]\le\sqrt{1-s}\,(\Vert LQ\Vert_{2}+\Vert Q\Vert_{2}).
```

Write $Q=\sum_{i<j}q_{ij}x_ix_j$ and extend the coefficients symmetrically. A singleton coefficient of LQ is $\sum_{j\ne i}a_j q_{ij}$. The sum of their squares is at most $2s\Vert Q\Vert_{2}^2$ by Cauchy. Each triple coefficient is a sum of three terms. Bounding its square by three times the sum of their squares and adding gives at most $3s\Vert Q\Vert_{2}^2$. There are no other terms. Thus

```math
1-\sum_i a_i^4=1-s^2+\Vert Q\Vert_{2}^2/2\le(5+\sqrt5)(1-s).
```

Apply this also to c. Put $u=|a|$, $v=|c|$ componentwise and $y_i=u_i v_i$. Then

```math
1-\sum_i y_i^2=\frac{2-\sum_i u_i^4-\sum_i v_i^4+\sum_i(u_i^2-v_i^2)^2}{2}
 \le (5+\sqrt5)(1-\sum_i y_i).
```

Indeed the squared difference sum is at most $4\Vert u-v\Vert ^2$ and $2(1-u\cdot v)=2-\Vert u\Vert ^2-\Vert v\Vert ^2+\Vert u-v\Vert ^2$. It follows that $\sum_i(y_i-y_i^2)\le K(1-S)$.

Now let $W_i=\mathbb E[1_{\rm success}a_i^2c_i^2]$. Independence before selection implies $\sum_i\sqrt{W_i}\le1$ by Cauchy. Also $\sum_i\max(0,H_i-W_i)\le KD$ by the last inequality. Finally $\min(t_i,H_i)\le\sqrt{t_iW_i}+\max(0,H_i-W_i)$. Summing proves the claim.

For four settings one can also see directly that

```math
\sum_i\sqrt{(H_i-D)_{+}}\le1 .
```

A sign on the four rows is a signed column, a signed fourth character $x_2x_3$, or has all four Walsh coefficients of magnitude $1/2$. In every pairing $b_i a_i c_i$ is at most the indicator of a joint choice of coordinate i plus $1-S$. With two half-magnitude lists $S\le3/4$, and with only one $S\le1/2$. The other cases follow directly. Average and use independence as above.

## What this tests in OPH

A deterministic replay with independent preparations at two outer observers, private local choices and a relay with access to both preparations meets the classical bound if each sign depends only on that observer's own source and setting. It cannot give the target above threshold under those hypotheses. To use the test, identify the delivered choices and signs in the observer books, assign each relay report including missing reports to the preselected trial, and check which external inputs or paths could coordinate the responses. A fitted joint preparation can give all the products at rate one. The quantum construction here supplies its sources and instruments. The executable law has yet to produce and isolate them.

Run `python3 -IBS settings.py` here. The [reader](settings.py) checks the two-qubit relay measurement, both weighted examples, the shared-source control and both error inequalities on all pairs of deterministic four-row sign lists and all eight sign labels. It also checks the reduced setting matrices through dimension 12 and the two-setting restriction on just one wing. The general-dimension arguments are analytic. A [finite test with random pairing](MATCHING.md) addresses drift, memory and sampling error.

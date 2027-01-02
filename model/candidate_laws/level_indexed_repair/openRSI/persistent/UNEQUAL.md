# Which of the earlier records must be the most accurate?

**2 January 2027 · Conditional theorem, standard mathematics.** Physics Commons problem [PC-014213](https://openrsi.foundation/openrsi-physics/commons/p/PC-014213/).

Several observers ask questions about one quantum system at successive times, and a record of every answer is kept. Later they merge their questions into one history. They want to use the sum rules of probability on it: the probability of a coarse alternative is the sum of the probabilities of its parts. Exact sum rules follow if every record is perfect, if the operators of different records commute with each other, and if every record commutes with all questions that come after its own one. This note keeps the two commutation conditions and allows errors in the records. The error of a record is the mean probability of a wrong entry, measured on runs in which only the questions of its own family are asked. A family contains the questions that are asked together in one kind of run. In the worst case the error of a record then counts with a **weight**. The weight is the number of answers of its own question, times the product of the numbers of answers of all later questions without the largest of these later numbers. The last question counts as a later one. So a guarantee that covers every experiment allows the smallest error for the record with the largest weight, up to the factors in Theorem 1. The contribution of a record saturates at the product of all later numbers of answers.

**Example.** A question with 10 answers is followed by a question with 1000 answers and by a last yes-no question. After the first question the numbers 1000 and 2 follow. Without the largest one this leaves 2, and the weight of the first record is $10\cdot 2=20$. After the second question only the number 2 follows. It is left out, and the weight of the second record is 1000. For a guarantee that covers every experiment with these numbers of answers, the error allowed for the second record is fifty times smaller than the one allowed for the first, up to constant factors. Let the two records commute with each other and with everything that happens after their questions. Let the first one be wrong with a probability of at most $10^{-6}$ and the second one with a probability of at most $10^{-8}$, each measured on runs in which the other question is not asked. Then no sum rule of the merged history fails by more than 0.028. In the other direction there is an experiment with the same numbers of answers, commuting and undisturbed records, a perfect first record, and an error of the second record of at most 1/1000, in which a sum rule fails by more than 0.09.

**What is new compared with the neighbouring note.** [How accurately must observers keep a growing history?](README.md) treats one error budget $\varepsilon$ for all records, under the same two commutation conditions. With $N$ the product of the numbers of answers of all questions before the last one, it finds the order $\sqrt{N\varepsilon}+N\varepsilon$. Its examples use a last question with more than $N$ answers. So for a guarantee that covers every last question, $N\varepsilon$ has to be small. Here we add:

- an upper bound in which every record enters with its own error and its own weight, and a lower bound for each record by itself
- examples for every list of numbers of answers and for every number of final answers, including a last yes-no question
- a weaker sufficient condition when few final answers occur. If a question after the first has more answers than the last question, the product $N$ can be replaced by the largest weight, which is smaller than $N$. In the example $N=10000$, and the largest weight is 1000. If no question after the first has more answers than the last question, the largest weight equals $N$, and this note gives no weaker condition.

## What the observers record and compare

**Events.** Let $\psi$ be a unit vector in a Hilbert space. A mixed preparation is covered by a purification with an auxiliary space on which all operators act trivially. The given unitary evolution carries all operators to one common time. A *projective measurement* with $n$ outcomes is a list of $n$ mutually orthogonal projections with sum 1. Some of them may vanish. There are $m\ge1$ projective measurements $P^1,\dots,P^m$ with $d_1,\dots,d_m\ge2$ outcomes, called *events*, and a *last test* $T$ with $K\ge2$ outcomes. They follow each other in this order. The observers have to agree on the order. No duration is inferred from it. Put $d_{m+1}=K$ and $N=d_1\cdots d_m$.

**Merged history.** A string of outcomes $h=(h_1,\dots,h_m)$ and an outcome $k$ of the last test have the branch vector

```math
v_{h,k}=T_kw_h,\qquad w_h=P^m_{h_m}\cdots P^1_{h_1}\psi .
```

For a set $S$ of pairs $(h,k)$ compare

```math
D(S)=\Bigl\Vert\sum_{(h,k)\in S}v_{h,k}\Bigr\Vert^2-\sum_{(h,k)\in S}\Vert v_{h,k}\Vert^2,\qquad \Delta=\max_S|D(S)| .
```

In a consistent history the first term is the probability of the coarse alternative $S$ and the second one is the sum of the probabilities of its parts. The sum rules say that $\Delta=0$. [McElwaine](https://doi.org/10.1103/PhysRevA.53.2021) defined $\Delta$ under the name maximum probability violation. It can exceed 1, because the first term need not be a probability in an inconsistent history.

**Families.** The events are divided into *families*. A family contains the questions that are asked together in one kind of run. The last test may belong to one of them or form a family of its own. Let $\mathrm{own}(j)$ be the set of events $i\lt j$ in the family of event $j$. When this family is considered alone, the events of all other families are omitted, and its branch vectors just before event $j$ are

```math
u_x=P^{i_r}_{x_r}\cdots P^{i_1}_{x_1}\psi,\qquad \mathrm{own}(j)=\lbrace i_1\lt \dots\lt i_r\rbrace ,
```

with $u_x=\psi$ if $\mathrm{own}(j)$ is empty. A family is *exactly consistent* if the branch vectors of its different histories are orthogonal. This implies all its sum rules.

**Records.** A record of event $j$ is a list $R^j$ of positive operators $R^j_b$ with sum 1 and the same labels $b$ as the event. These operators are its *effects*. They describe a measurement after the last test that is made in order to find out the outcome of event $j$. Two conditions are required:

- **(i)** $R^i_a$ and $R^j_b$ commute for $i\ne j$ and all labels $a$ and $b$
- **(ii)** $R^j_b$ commutes with all projections of the events $P^i$ with $i>j$ and of the last test.

Condition (ii) includes the later events of the same family. The effects of one record need not commute with each other, with their own event, or with earlier events. The last test needs no record. A typical case is a separate register that interacts at the time of the event and is left alone afterward.

**Error.** The error of the record of event $j$ is measured on the family of event $j$ alone. It is the mean probability that the record shows a label different from the outcome,

```math
\sum_{x,b}\langle P^j_bu_x,\,(1-R^j_b)P^j_bu_x\rangle .
```

A bound on the error for each single outcome implies the same bound on this mean.

**Numbers.** For $0\le j\le m$ put

```math
\Pi_j=\prod_{i=j+1}^{m+1}d_i,\qquad M_j=\max_{j\lt i\le m+1}d_i,\qquad G_j=\frac{\Pi_j}{M_j}.
```

So $\Pi_j$ is the product of all later numbers of outcomes including $K$, and $G_j$ is the same product without its largest factor. In particular $\Pi_m=M_m=K$ and $G_m=1$. The weight of the record of event $j$ is $d_jG_j$. Let $\ell_j$ be the least common multiple of $d_{j+1},\dots,d_m$ with $\ell_m=1$, and let $H_j=d_{j+1}+\dots+d_m$.

**What one observer can predict for another.** Each observer can estimate the error of its own record on runs with its own family. Suppose that the observers exchange these errors, the order of the events, and the numbers of outcomes, and that conditions (i) and (ii) hold. Then each of them can state, before any run with all questions, how far a probability in the merged history can miss the sum over its parts. They can also see whose record limits this guarantee.

## The theorems

**Theorem 1 (each record by itself).** Let $m\ge1$, let $d_1,\dots,d_m\ge2$, and let $K\ge2$.

**(a) Upper bound.** Let events with $d_1,\dots,d_m$ outcomes be followed by a last test with $K$ outcomes, and let the events be divided into families in any way. Let the records satisfy conditions (i) and (ii), and let the error of the record of event $j$, measured on the family of event $j$ alone, be at most $\varepsilon_j\in[0,1]$ for every $j$. Then

```math
\Delta\le23\,\sigma+78\,\sigma^2,\qquad \sigma=\sum_{j=1}^m\sqrt{A_j},\qquad A_j=\min\lbrace\varepsilon_jd_jG_j,\ \Pi_j\rbrace .
```

**(b) Lower bound.** Let $1\le j\le m$ and $0\lt\varepsilon\le1$. Put $\rho_m=1$ and, for $j\lt m$,

```math
\rho_j=\max\Bigl\lbrace\min\Bigl\lbrace1,\frac{M_j}{\ell_j}\Bigr\rbrace,\ \min\Bigl\lbrace\frac14,\frac{M_j}{8H_j}\Bigr\rbrace\Bigr\rbrace .
```

There are a state, events with $d_1,\dots,d_m$ outcomes, a last test with $K$ outcomes, and records that satisfy conditions (i) and (ii), with the following properties. One family consists of event $j$, and the other family consists of all other events and the last test. Both families are exactly consistent. The record of event $j$ has an error of at most $\varepsilon$, and all other records have error zero. The merged history has

```math
\Delta\ge0.009\sqrt{\rho_jA_j}+0.00019\,\rho_jA_j,\qquad A_j=\min\lbrace\varepsilon d_jG_j,\ \Pi_j\rbrace .
```

Part (b) covers every event $j$, every list of numbers of outcomes, and every $K$. For $j\lt m$ we have $H_j\le(m-j)M_j$ and hence $\rho_j\ge1/(8(m-j))$.

**Theorem 2 (one error budget for all records).** Let $m\ge1$, let $d_1,\dots,d_m\ge2$, let $K\ge2$ and $0\lt\varepsilon\le1$, and put

```math
A=\max_{1\le j\le m}A_j,\qquad A_j=\min\lbrace\varepsilon d_jG_j,\ \Pi_j\rbrace .
```

**(a)** Let events with $d_1,\dots,d_m$ outcomes, followed by a last test with $K$ outcomes, be divided into families in any way. Let their records satisfy conditions (i) and (ii), and let every record have an error of at most $\varepsilon$, measured on the family of its event alone. Then

```math
\Delta\le160\sqrt A+3700\,A .
```

**(b)** Let $j$ be an index with $A_j=A$. If $\ell_j\le M_j$, there are two exactly consistent families with these numbers of outcomes and records that satisfy conditions (i) and (ii), with errors of at most $\varepsilon$ on the family of the event alone, for which

```math
\Delta\ge0.009\sqrt A+0.00019\,A .
```

**(c)** If $\ell_j>M_j$, there are two such families with

```math
\Delta\ge0.009\sqrt{\rho A}+0.00019\,\rho A,\qquad \rho=\max\Bigl\lbrace\frac{M_j}{\ell_j},\ \frac1{8(m-j)}\Bigr\rbrace .
```

**How close are the bounds?** Put $\rho=1$ if $\ell_j\le M_j$. The index $j$ with $A_j=A$, and with it $\rho$, can depend on $\varepsilon$. The condition $\ell_j\le M_j$ holds for all $j$ in each of these cases: $m\le2$; the numbers $d_2,\dots,d_m$ are powers of one integer; $K\ge\ell_1$. Then the two bounds of Theorem 2 agree up to absolute constants. In general they agree up to an absolute constant times $1/\rho$, and $1/\rho\le8m$. The constants are far apart and have not been optimized. The right side of Theorem 2(a) is below 1 only for $A\lt3.1\times10^{-5}$. The explicit bound in the proof is much smaller, and the number 0.028 in the example comes from it.

**Special cases.**

1. For a single event with $d$ outcomes, $A=\min\lbrace d\varepsilon,K\rbrace$.
2. If $K\ge d_j$ for all $j$, then $A=N\varepsilon$. If $K\ge d_j$ for all $j\ge2$, then $A=(N/d_1)\min\lbrace d_1\varepsilon,K\rbrace$.
3. If all events have $d$ outcomes and $m\ge2$, then $A=d^{m-1}\min\lbrace d,K\rbrace\varepsilon$.
4. Let $Q=\max_jd_jG_j$ be the largest weight. Then $A\le Q\varepsilon\le N\varepsilon$, and $A=Q\varepsilon$ if $A\le1$. We have $Q=N$ if $K\ge d_i$ for all $i\ge2$, and $Q\lt N$ otherwise.
5. Let $m\ge2$, let $b$ be the largest of the numbers $d_2,\dots,d_m$, and let $\Lambda$ be the least common multiple of $1,2,\dots,b$. Then the number $\rho$ of Theorem 2 is at least $\min\lbrace1,3/\Lambda\rbrace$, for all $m$, $d_1$, $K$ and $\varepsilon$.

*Proof.* In case 1, $G_1=1$ and $\Pi_1=K$. If $K\ge d_j$ for all $j\ge2$, then $M_j=K$ and $G_j=d_{j+1}\cdots d_m$ for all $j$. Hence $d_jG_j=d_j\cdots d_m$ and $\Pi_j=d_{j+1}\cdots d_mK$ are largest for $j=1$, and $A=A_1=\min\lbrace\varepsilon N,(N/d_1)K\rbrace$. The second term is at least $\varepsilon N$ if also $K\ge d_1$. In case 3, $d_jG_j=d^{m-j}\min\lbrace d,K\rbrace$ for $j\lt m$ and $d_mG_m=d$. Since $m\ge2$ and $d,K\ge2$, the largest of these numbers is $d^{m-1}\min\lbrace d,K\rbrace$, and it is at most $\Pi_1=d^{m-1}K$. In case 4, $M_j\ge K$ gives $d_jG_j\le d_j\cdots d_m\le N$. Since $\Pi_j\ge2$, $A\le1$ implies $A_j=\varepsilon d_jG_j$ for all $j$. If $K\ge d_i$ for all $i\ge2$, then $d_1G_1=N$. Otherwise $M_1>K$, so that $d_1G_1=NK/M_1\lt N$, and $d_jG_j\le d_j\cdots d_m\lt N$ for $j\ge2$. In case 5, $\ell_j\le\Lambda$. If $\ell_j>M_j$, the numbers $d_{j+1},\dots,d_m$ are not all equal. Then $M_j\ge3$ and $\rho\ge3/\Lambda$. Otherwise $\rho=1$. ∎

By case 4, $Q\varepsilon\to0$ is sufficient for $\Delta\to0$ under the conditions of Theorem 2(a). It is also necessary for a guarantee that covers all experiments with the given numbers of outcomes, when $\rho$ is bounded away from zero. This is the case when $m$ is bounded, and also when $d_2,\dots,d_m$ are bounded.

**Which record?** By Theorem 1(a) the merged history is approximately consistent if $\sum_j\sqrt{\varepsilon_jd_jG_j}$ is small. Consider a guarantee that covers all experiments with the given numbers of outcomes. By Theorem 1(b) it requires that $\rho_j\varepsilon_jd_jG_j$ is small for each $j$, even when all other records are perfect. The number of earlier events does not matter. For equal numbers $d\ge2$ the record of an event $j\lt m$ needs an error well below $d^{-(m-j)}/\min\lbrace d,K\rbrace$, so an earlier record has to be more accurate than a later one. For unequal numbers a later record can be the critical one, as in the example with 10 and 1000 answers.

## Why both commutation conditions are needed

**Without condition (i).** Take two qubits in the state $(|00\rangle+|11\rangle)/\sqrt2$. Event 1 measures $Z$ on the first qubit, event 2 measures $X$ on the second qubit, and the last test measures $Z$ on the second qubit. The record of event 1 is $Z$ on the first qubit, and the record of event 2 is $X$ on the first qubit. Both records have error zero on the families $\lbrace1\rbrace$ and $\lbrace2,T\rbrace$, which are exactly consistent, and both satisfy condition (ii). They do not commute with each other. For outcomes $a$, $b$, $k$ in $\lbrace0,1\rbrace$ the branch vector is $(-1)^{b(a+k)}|a\rangle|k\rangle/(2\sqrt2)$. For $a=k$ the two vectors with $b=0,1$ are equal. The coarse alternative $a=k$ consists of two such pairs, which are orthogonal to each other, and each pair contributes $1/2-1/4=1/4$ to $D$. Hence $\Delta\ge1/2$ at error zero.

**Without condition (ii).** Let $\psi=d^{-1/2}\sum_b|b\rangle$, let the event and its record both be the measurement in the basis of the vectors $|b\rangle$, and let $T_1$ be the projection onto $\psi$. The event is the only member of its family, and the last test forms a family of its own. The record has error zero on the family of the event, and the set of all pairs $(b,1)$ has $D=1-1/d$. Examples of this kind with records in separate systems are due to [Titov, PCR-2818](https://github.com/OpenRSI-Foundation/physics-commons/issues/2818).

## Two lemmas

**Lemma 1 (projective records).** For every experiment with records that satisfy conditions (i) and (ii) there is an experiment in a larger Hilbert space that has the same numbers of outcomes, the same $\Delta$ and the same errors, and whose records are projective and satisfy conditions (i) and (ii).

*Proof.* Consider one record $R=R^j$ with labels $1,\dots,d$, and let $f_0,f_1,\dots,f_d$ be an orthonormal basis of $\mathbb C^{d+1}$. Let $V$ be the isometry $V\phi=\sum_b\sqrt{R_b}\phi\otimes f_b$ from the Hilbert space $\mathcal H$ to $\mathcal H\otimes\mathbb C^d$. On $\mathcal H\oplus(\mathcal H\otimes\mathbb C^d)=\mathcal H\otimes\mathbb C^{d+1}$, with $\mathcal H$ identified with $\mathcal H\otimes f_0$, the operator

```math
U=\begin{pmatrix}0&V^\ast\\V&1-VV^\ast\end{pmatrix}
```

is self-adjoint and satisfies $U^2=1$, since $V^\ast V=1$. Write $E_b$ for the projection onto $f_b$. Put $\hat R_b=U(1\otimes E_b)U$ for $b\ge2$ and $\hat R_1=U(1\otimes(E_0+E_1))U$. These are orthogonal projections with sum 1, and for $\phi\in\mathcal H$ one finds $\langle\phi\otimes f_0,\hat R_b(\phi\otimes f_0)\rangle=\langle\phi,R_b\phi\rangle$.

Use a separate auxiliary space for each $j$, start all of them in $f_0$, and let the events and the last test act as $P\otimes1$. This changes neither $\Delta$ nor the errors. The entries of $U$ are limits of polynomials in the operators $R^j_b$. Therefore the new record $j$ commutes with everything of the form $X\otimes1$ for which $X$ commutes with $R^j$, and the new records of different events commute. ∎

**Lemma 2 (strings of measurements).** Let $E^1,\dots,E^r$ be projective measurements with $n_1,\dots,n_r$ outcomes, and let $c$ be a complex function of the strings $a=(a_1,\dots,a_r)$ with $|c(a)|\le1$. Then

```math
\Bigl\Vert\sum_ac(a)\,E^r_{a_r}\cdots E^1_{a_1}\Bigr\Vert^2\le\frac{n_1n_2\cdots n_r}{\max_in_i}.
```

*Proof.* Let $n_i$ be the largest of the numbers. Write $a=(x,b,y)$ with $x=(a_1,\dots,a_{i-1})$, $b=a_i$ and $y=(a_{i+1},\dots,a_r)$, and use orthonormal bases $|x\rangle$ and $|y\rangle$ labelled by these strings. The maps

```math
V\phi=\sum_x|x\rangle\otimes E^{i-1}_{a_{i-1}}\cdots E^1_{a_1}\phi,\qquad V'\phi=\sum_y|y\rangle\otimes E^{i+1}_{a_{i+1}}\cdots E^r_{a_r}\phi
```

are isometries, since the squared norms of the parts of a vector in a projective measurement add up to its squared norm. Let $C_b$ be the matrix with the entry $c(x,b,y)$ in row $y$ and column $x$. Then

```math
\sum_ac(a)\,E^r_{a_r}\cdots E^1_{a_1}=V'^{\ast}\Bigl(\sum_bC_b\otimes E^i_b\Bigr)V .
```

The projections $E^i_b$ are mutually orthogonal, so the norm of the operator in parentheses is at most the largest of the norms $\Vert C_b\Vert$. The matrix $C_b$ has $n_1\cdots n_r/n_i$ entries of modulus at most 1, and the square of its norm is at most the sum of the squares of their moduli. ∎

## Proof of the upper bounds

By Lemma 1 we may assume that the records are projective. We compare the merged history with an ideal one, in which the records take the place of the events. The ideal history satisfies all sum rules.

**Replacing one event.** Let $P$ and $R$ be projective measurements with $d$ outcomes and $\phi$ a vector. Then

```math
\sum_b\Vert(P_b-R_b)\phi\Vert^2\le d\sum_b\Vert(1-R_b)P_b\phi\Vert^2 .
```

Indeed $(P_b-R_b)\phi=(1-R_b)P_b\phi-R_b\sum_{c\ne b}P_c\phi$, and the two terms are orthogonal. The Cauchy–Schwarz inequality bounds the square of the second one by $(d-1)\sum_{c\ne b}\Vert R_bP_c\phi\Vert^2$. The sum of this over $b$ is $(d-1)\sum_c\Vert(1-R_c)P_c\phi\Vert^2$. Applied to event $j$ and its branch vectors $u_x$ this gives the *replacement estimate*

```math
\sum_{x,b}\Vert(P^j_b-R^j_b)u_x\Vert^2\le d_j\varepsilon_j .
```

For a string $x$ of outcomes of the events in $\mathrm{own}(j)$ let $R_x$ be the product of the corresponding record projections. Then the *prefix estimate* holds,

```math
\Bigl(\sum_x\Vert u_x-R_x\psi\Vert^2\Bigr)^{1/2}\le\omega_j,\qquad \omega_j=\sum_{i\in\mathrm{own}(j)}\sqrt{d_i\varepsilon_i}.
```

To see this, replace the events in $u_x$ by their records one at a time, starting with the latest one. The term that belongs to $i\in\mathrm{own}(j)$ is a vector $(P^i_b-R^i_b)u_{x'}$, where $x'$ belongs to $\mathrm{own}(i)$, multiplied from the left by record projections of later events of the family. The sum over the labels of these projections preserves the sum of the squared norms. Each term is therefore bounded by the replacement estimate, and the triangle inequality gives the claim.

**Comparison with the ideal history.** For a set $S$ put

```math
X=\sum_{(h,k)\in S}T_kw_h,\qquad Y=\sum_{(h,k)\in S}T_kR_h\psi,\qquad R_h=R^m_{h_m}\cdots R^1_{h_1}.
```

The operators $T_kR_h$ are mutually orthogonal projections by conditions (i) and (ii). Hence $\Vert Y\Vert^2=\sum_S\Vert T_kR_h\psi\Vert^2\le1$. Let $\delta$ and $B$ be numbers such that, for all sets $S$,

```math
\Vert X-Y\Vert\le\delta,\qquad \Bigl(\sum_h\Vert w_h-R_h\psi\Vert^2\Bigr)^{1/2}\le B .
```

Then the *explicit bound* holds,

```math
|D(S)|\le2\delta+\delta^2+\min\lbrace2B,1\rbrace .
```

The first two terms bound the difference of $\Vert X\Vert^2$ and $\Vert Y\Vert^2$. The third one bounds the difference of $\sum_S\Vert T_kw_h\Vert^2$ and $\sum_S\Vert T_kR_h\psi\Vert^2$. Both sums lie in $[0,1]$, and their difference is at most $2B$ by the Cauchy–Schwarz inequality, since the squared norms of the parts $T_k\phi$ add up to $\Vert\phi\Vert^2$.

Replace the events by their records one at a time, starting with the first one. This gives the *telescoping identity*

```math
w_h-R_h\psi=\sum_{j=1}^mP^m_{h_m}\cdots P^{j+1}_{h_{j+1}}(P^j_{h_j}-R^j_{h_j})R_g\psi,
```

where $g=(h_1,\dots,h_{j-1})$ and $R_g$ is the product of the record projections of the events $1,\dots,j-1$ with these labels. By conditions (i) and (ii), $R_g$ commutes with all operators to its left. Split $g=(g',x)$, where $x$ belongs to $\mathrm{own}(j)$ and $g'$ contains the other labels. Then $R_g=R_{g'}R_x$.

**Distance of the lists.** We determine $B$. In the term $j$ of the telescoping identity the sums of the squared norms over $h_{j+1},\dots,h_m$ and over $g'$ can be carried out. This leaves $\sum_{x,b}\Vert(P^j_b-R^j_b)R_x\psi\Vert^2$. Replace $R_x\psi$ by $u_x$ and use the replacement estimate and the prefix estimate together with $\sum_b\Vert(P^j_b-R^j_b)\phi\Vert^2\le4\Vert\phi\Vert^2$. So we can take

```math
B=\sum_{j=1}^m\bigl(\sqrt{d_j\varepsilon_j}+2\omega_j\bigr).
```

**Distance of the sums.** We determine $\delta$. Let $X_j$ be the contribution of the term $j$ of the telescoping identity to $X-Y$. It has the form $X_j=\sum_gR_g\Xi_g\psi$ with

```math
\Xi_g=\sum_{\substack{(h,k)\in S\\(h_1,\dots,h_{j-1})=g}}T_kP^m_{h_m}\cdots P^{j+1}_{h_{j+1}}(P^j_{h_j}-R^j_{h_j}).
```

Write $\Xi_g=\sum_bC_b(P^j_b-R^j_b)$, where $C_b$ depends on $g$ and is a sum over strings of the measurements $P^{j+1},\dots,P^m,T$ with coefficients 0 and 1. By Lemma 2, the norm of $\sum_bC_bP^j_b$ is at most $\sqrt{G_{j-1}}$, and the norm of $C_b$ is at most $\sqrt{G_j}$. Since $C_b$ commutes with $R^j$, the vectors $C_bR^j_b\phi$ are orthogonal for different $b$, and the norm of $\sum_bC_bR^j_b$ is at most $\sqrt{G_j}\le\sqrt{G_{j-1}}$. This gives the *first estimate*

```math
\Vert\Xi_g\Vert\le2\sqrt{G_{j-1}},\qquad \Vert X_j\Vert\le2\sqrt{G_{j-1}} .
```

Its second part follows from $\Vert X_j\Vert^2=\sum_g\Vert\Xi_gR_g\psi\Vert^2$.

For small errors there is a better bound. Let $X_j'=\sum_gR_g\Xi_gu_x$ with $g=(g',x)$. Since $R_g\Xi_g\psi=R_g\Xi_gR_x\psi$, the first estimate and the prefix estimate give

```math
\begin{aligned}
\Vert X_j-X_j'\Vert^2&=\sum_{g',x}\Vert\Xi_gR_g(R_x\psi-u_x)\Vert^2\\ &\le4G_{j-1}\sum_x\Vert R_x\psi-u_x\Vert^2\le4G_{j-1}\,\omega_j^2 .
\end{aligned}
```

To estimate $X_j'$ split it with the projections $R^j_a$. For each $a$,

```math
R^j_a\Xi_g=\sum_bC_bR^j_aP^j_b-C_aR^j_a=\sum_{b\ne a}(C_b-C_a)R^j_aP^j_b,
```

because $\sum_bP^j_b=1$. The operator $C_b-C_a$ is a sum over strings with coefficients of modulus at most 1, so the square of its norm is at most $G_j$ by Lemma 2. The Cauchy–Schwarz inequality over the $d_j-1$ values of $b$ yields

```math
\begin{aligned}
\Vert X_j'\Vert^2&=\sum_{g',x,a}\Vert R_gR^j_a\Xi_gu_x\Vert^2\\ &\le(d_j-1)G_j\sum_{g',x}\sum_{a\ne b}\Vert R_gR^j_aP^j_bu_x\Vert^2\\ &\le(d_j-1)G_j\sum_{x,b}\Vert(1-R^j_b)P^j_bu_x\Vert^2\le(d_j-1)G_j\varepsilon_j .
\end{aligned}
```

Together with the first estimate we can take

```math
\delta=\sum_{j=1}^m\min\Bigl\lbrace2\sqrt{G_{j-1}},\ \sqrt{(d_j-1)G_j\varepsilon_j}+2\sqrt{G_{j-1}}\,\omega_j\Bigr\rbrace .
```

With these values of $B$ and $\delta$ the explicit bound can be evaluated for every experiment that satisfies the conditions of Theorem 1(a).

**Summation.** If one factor of at least 2 is added to a product of numbers that are at least 2, the product without its largest factor grows by a factor of at least 2. Hence $G_i\ge2^{j-i}G_j$ for $i\le j$. Moreover $G_j\le\Pi_j$ and $G_{j-1}\le\Pi_j$.

First we bound $\delta$. We use that $\min\lbrace a,b+c\rbrace\le\min\lbrace a,b\rbrace+\min\lbrace a,c\rbrace$ for nonnegative numbers. The first part of the term $j$ of $\delta$ is at most $\min\lbrace2\sqrt{\Pi_j},\sqrt{d_jG_j\varepsilon_j}\rbrace\le2\sqrt{A_j}$. The second part is at most

```math
2\sqrt{G_{j-1}}\min\lbrace1,\omega_j\rbrace\le2\sum_{i\lt j}\sqrt{G_{j-1}}\min\lbrace1,\sqrt{d_i\varepsilon_i}\rbrace .
```

Here $\sqrt{G_{j-1}}\le2^{-(j-1-i)/2}\sqrt{G_i}$ and $G_i\min\lbrace1,d_i\varepsilon_i\rbrace\le A_i$. The sum over all $j>i$ gives at most $2\sqrt{A_i}\sum_{r\ge0}2^{-r/2}=(4+2\sqrt2)\sqrt{A_i}$. Hence $\delta\le(6+2\sqrt2)\sigma$.

Next we bound $\min\lbrace2B,1\rbrace$. If $d_i\varepsilon_i>2$ for some $i$, then $A_i\ge\min\lbrace2G_i,\Pi_i\rbrace\ge2$ and $\min\lbrace2B,1\rbrace\le1\le\sigma$. Otherwise $d_i\varepsilon_iG_i\le2G_i\le\Pi_i$ for all $i$, so that $A_i=d_i\varepsilon_iG_i\ge2^{m-i}d_i\varepsilon_i$ and

```math
2B\le\sum_{i=1}^m\bigl(2+4(m-i)\bigr)\sqrt{d_i\varepsilon_i}\le\sum_{i=1}^m\frac{2+4(m-i)}{2^{(m-i)/2}}\sqrt{A_i}\le5\,\sigma .
```

The explicit bound now gives

```math
|D(S)|\le(17+4\sqrt2)\,\sigma+(6+2\sqrt2)^2\sigma^2\le23\,\sigma+78\,\sigma^2 .
```

This proves Theorem 1(a). ∎

**Proof of Theorem 2(a).** Let $\varepsilon_j=\varepsilon$ for all $j$. Let $t\ge2$ be the last index with $d_t=M_1$, the largest of $d_2,\dots,d_{m+1}$. We claim

```math
A_i\le2^{-(i-1)}A_1\quad(i\lt t),\qquad A_i\le2^{-(i-t)}A_t\quad(t\le i\le m).
```

For $i\lt t$ we have $M_i=M_1$. Since $\Pi_1=d_2\cdots d_i\Pi_i$, both $\Pi_i$ and $d_i\Pi_i/M_1$ are smaller than the corresponding numbers for $i=1$ by a factor of at least $2^{i-1}$. For $i>t$ we have $\Pi_t\ge2^{i-t}\Pi_i$, $G_t\ge2^{i-t}G_i$ and $d_t\ge d_i$. This proves the claim. It gives $\sigma\le2\sqrt A\sum_{r\ge0}2^{-r/2}=(4+2\sqrt2)\sqrt A$, and Theorem 1(a) gives $\Delta\le158\sqrt A+3640A$. ∎

## Proof of the lower bounds

**Idea.** The state has a large component that passes all events with the outcome 0, and a small component of weight $p$ that the second family does not see. Event $j$ splits the small component into many parts. The later events lead these parts to the last test along all strings of outcomes, or along at least half of the strings, with amplitudes of equal modulus. There they interfere with the large component.

**Lemma 3 (flat strings).** Let $r\ge0$, $n_1,\dots,n_r\ge2$ and $1\le s\le q$, and let $e_0,\dots,e_{q-1}$ be an orthonormal basis of $\mathbb C^q$. Suppose that all $n_i$ divide $q$, and put $\nu=1$, or suppose that $q\ge2(n_1+\dots+n_r)$, and put $\nu=1/2$. There are projective measurements $F^1,\dots,F^r$ on $\mathbb C^q$ with $n_1,\dots,n_r$ outcomes $0,1,\dots$, an orthonormal basis $t_1,\dots,t_q$, and a set $Z$ of pairs $(u,a)$ of a number $0\le u\lt s$ and a string $a$ of outcomes, such that $Z$ has at least $\nu sn_1\cdots n_r$ elements, contains the pair of $u=0$ and the string $0\dots0$, and

```math
\bigl|\langle t_k,F^r_{a_r}\cdots F^1_{a_1}e_u\rangle\bigr|=(q\,n_1\cdots n_r)^{-1/2}
```

for all $(u,a)\in Z$ and all $k$.

*Proof.* One step starts from an orthonormal basis and one of the numbers, $n$. Form $\lfloor q/n\rfloor$ disjoint groups of $n$ basis vectors. Let $e_{a,c}$ with $0\le a\lt n$ be the vectors of group $c$, and put

```math
\tilde e_{b,c}=n^{-1/2}\sum_ae^{2\pi iab/n}e_{a,c}.
```

These vectors and the old basis vectors that lie in no group form the new basis. Let $F_b$ be the projection onto the span of the vectors $\tilde e_{b,c}$ for all $c$, and for $b=0$ also of the vectors that lie in no group. Then $F_be_{a,c}=n^{-1/2}e^{-2\pi iab/n}\tilde e_{b,c}$. So $F_b$ maps each vector that lies in a group to a vector of the new basis, up to a factor of modulus $n^{-1/2}$. Carry out such a step for $n_1$, then for $n_2$ with the new basis, and so on. Let $f_0,\dots,f_{q-1}$ be the last basis and $t_k=q^{-1/2}\sum_xe^{2\pi i(k-1)x/q}f_x$.

For a pair $(u,a)$ follow the vector $e_u$ through the projections $F^1_{a_1},F^2_{a_2},\dots$ in turn. Let $Z$ be the set of the pairs for which it lies in a group in every step. For these pairs the asserted equation holds. If all $n_i$ divide $q$, every vector lies in a group in every step, and $Z$ contains all pairs.

In the second case fewer than $n_i$ vectors lie in no group in step $i$. Choose the groups at random, uniformly and independently in different steps. Consider a fixed pair $(u,a)$. If the vector lies in a group in all steps before step $i$, then a vector of the current basis arrives at step $i$, up to a factor, and it depends on the earlier steps only. So the probability that step $i$ is the first one in which it lies in no group is at most $n_i/q$, and $(u,a)$ is not in $Z$ with a probability of at most $\sum_in_i/q\le1/2$. On average $Z$ contains at least half of all pairs, and some choice of the groups attains this. Since $Z$ is not empty, we can number the vectors $e_u$ with $u\lt s$ and the outcomes of each measurement such that the pair of $u=0$ and the string $0\dots0$ is in $Z$. ∎

**Numbers of the example.** Fix $j$ and $\varepsilon$. Let $W=d_{j+1}\cdots d_m$, with $W=1$ for $j=m$, so that $\Pi_j=WK$. There are two versions. In the first one $q$ is a multiple of the numbers $d_{j+1},\dots,d_m$. In the second one, for $j\lt m$, it is larger than their sum:

```math
\begin{aligned}
q&=\ell_j\max\lbrace1,\lfloor M_j/\ell_j\rfloor\rbrace,&\nu&=1,\\ q&=\max\lbrace K,2H_j\rbrace,&\nu&=\tfrac12 .
\end{aligned}
```

In both versions put

```math
s=\min\Bigl\lbrace q,\Bigl\lfloor\frac{d_j}2\Bigr\rfloor\Bigr\rbrace,\quad L=\Bigl\lfloor\frac{d_j}s\Bigr\rfloor,\quad \kappa=\min\lbrace q,K-1\rbrace,\quad p=\min\Bigl\lbrace\frac1{11},\frac{L\varepsilon}2\Bigr\rbrace .
```

Then Lemma 3 applies to the numbers $d_{j+1},\dots,d_m$ with this $\nu$. Moreover $q>M_j/2$, $L\ge2$ and $d_j/2\lt Ls\le d_j$.

**State.** The Hilbert space is $\mathbb C^\kappa\oplus(\mathbb C^L\otimes\mathbb C^q)$ with orthonormal bases $g_1,\dots,g_\kappa$ of $\mathbb C^\kappa$, $|0\rangle,\dots,|L-1\rangle$ of $\mathbb C^L$, and $e_0,\dots,e_{q-1}$ of $\mathbb C^q$. Let

```math
\eta=\frac1{\sqrt L}\sum_{l=0}^{L-1}|l\rangle,\qquad \chi=\frac1{\sqrt L}\sum_{l=0}^{L-1}e^{2\pi il/L}|l\rangle .
```

These vectors are orthogonal because $L\ge2$. The state is

```math
\psi=\sqrt{\frac{1-p}\kappa}\,\sum_{k=1}^\kappa g_k+\sqrt{\frac ps}\,\sum_{u=0}^{s-1}\chi\otimes e_u .
```

**Events.** For $i\lt j$ let $P^i_0=1$. Event $j$ has the labels $(l,u)$ with $0\le l\lt L$ and $0\le u\lt s$, and $(0,0)$ is the label 0. Its projections are the projections onto the vectors $|l\rangle\otimes e_u$, except that $P^j_0$ is the sum of the projection onto $|0\rangle\otimes e_0$ and the projection onto the orthogonal complement of all $|l\rangle\otimes e_u$ with $u\lt s$. For $i>j$ let

```math
P^i_b=|\eta\rangle\langle\eta|\otimes F^i_b\quad(b\ne0),\qquad P^i_0=1-\sum_{b\ne0}P^i_b,
```

where $F^{j+1},\dots,F^m$, $t_1,\dots,t_q$ and the set $Z$ are taken from Lemma 3. For $1\le k\le\kappa$ the projection $T_k$ of the last test is the projection onto

```math
\tau_k=\frac1{\sqrt2}\bigl(g_k+e^{i\theta_k}\,\eta\otimes t_k\bigr)
```

with phases $\theta_k$ that are fixed below, and $T_0=1-\sum_kT_k$. Unused labels have the projection 0.

**Records.** For $i\ne j$ let $R^i_0=1$. Let $\pi=1-|\eta\rangle\langle\eta|$ on $\mathbb C^L$ and

```math
R^j_{(l,u)}=\pi|l\rangle\langle l|\pi\otimes|e_u\rangle\langle e_u|\quad\text{for }(l,u)\ne(0,0),
```

and let $R^j_0$ be the difference of 1 and the sum of these operators. It is positive, because the operators $\pi|l\rangle\langle l|\pi$ have the sum $\pi$. All effects of this record with a label other than 0 vanish on $\mathbb C^\kappa$ and on $\eta\otimes\mathbb C^q$. They therefore commute with the later events and the last test. This is condition (ii). Condition (i) holds because all other records are constant.

**Errors and consistency.** For $(l,u)\ne(0,0)$ the branch vectors of event $j$ are $\sqrt{p/(Ls)}e^{2\pi il/L}|l\rangle\otimes e_u$. For the label 0 the branch vector consists of the corresponding vector with $l=u=0$ and the component of $\psi$ in $\mathbb C^\kappa$. Since $\Vert\pi|l\rangle\Vert^2=1-1/L$, the record shows the correct label with a probability of at least $(1-1/L)^2$ on each part of the small component, and with certainty on $\mathbb C^\kappa$. The error is at most

```math
p\Bigl[1-\Bigl(1-\frac1L\Bigr)^2\Bigr]\le\frac{2p}L\le\varepsilon .
```

The events $i>j$ satisfy $P^i_0\psi=\psi$, because $\chi$ is orthogonal to $\eta$. In the family of all events except $j$ every outcome before the last test is thus 0 with certainty, the constant records have no error, and the vectors $T_k\psi$ are orthogonal. The family of event $j$ has the orthogonal branch vectors $P^j_b\psi$. Both families are exactly consistent.

**Amplitudes.** In the merged history let $a=(b,a_{j+1},\dots,a_m)$ be a string of outcomes of the events $j,\dots,m$, where $b=(l,u)$. There are $n=LsW$ such strings. Call $a$ *regular* if the pair of $u$ and $(a_{j+1},\dots,a_m)$ is in $Z$. The string 0 is regular. Let $n'$ be the number of regular strings. Then $n'\ge\nu n$, and $n'\ge2$ because $l$ takes $L\ge2$ values. All events $i>j$ commute with $|\eta\rangle\langle\eta|\otimes1$ and with the projection onto $\mathbb C^\kappa$. So $v_{a,k}=z_{a,k}\tau_k$ for $1\le k\le\kappa$, and for regular $a$

```math
\begin{gathered}
z_{a,k}=\alpha\,\delta_{a,0}+\beta\,e^{-i\theta_k}\zeta_{a,k},\qquad|\zeta_{a,k}|=1,\\ \alpha^2=\frac{1-p}{2\kappa},\qquad \beta^2=\frac12\cdot\frac p{Ls}\cdot\frac1L\cdot\frac1{qW}=\frac p{2Lqn}.
\end{gathered}
```

The four factors of $\beta^2$ come from $\tau_k$, from $P^j_b\psi$, from the scalar product of $\eta$ and $|l\rangle$, and from Lemma 3. Since $p\le1/11$, $L\ge2$, $n\ge2$ and $\kappa\le q$,

```math
\frac{\alpha^2}{\beta^2}=\frac{1-p}p\cdot\frac{Lnq}\kappa\ge40>4\pi^2 .
```

**Violation.** Let $S$ contain the pairs $(a,k)$ with $1\le k\le\kappa$ for which $a=0$, or $a$ is regular and the real part of $\bar z_{0,k}z_{a,k}$ is positive. Fix $k$ and omit it from the notation. Write $z_0=|z_0|e^{i\gamma}$ and let

```math
Y=\sum_a\max\lbrace0,\mathrm{Re}(e^{-i\gamma}z_a)\rbrace=\beta\sum_a\max\lbrace0,\cos(\arg\zeta_a-\theta-\gamma)\rbrace,
```

where the sums run over the regular strings $a\ne0$. As $\theta$ runs through a full period, $\theta+\gamma(\theta)$ takes every value modulo $2\pi$, since $z_0=\alpha+\beta e^{-i\theta}\zeta_0$ does not wind around the origin. The average of $\max\lbrace0,\cos\phi\rbrace$ over a period is $1/\pi$. We can therefore choose $\theta$ such that $Y\ge(n'-1)\beta/\pi\ge n'\beta/(2\pi)$. The contribution of $k$ to $D(S)$ is at least

```math
2|z_0|Y+Y^2-(n'-1)\beta^2\ge2(\alpha-\beta)Y+Y^2-\pi\beta Y\ge\alpha Y+Y^2,
```

where the last step needs $\alpha\ge(2+\pi)\beta$. This holds because $\alpha\ge2\pi\beta$. With $n'\ge\nu n$ the sum over $k$ gives

```math
D(S)\ge\frac{\kappa\alpha\beta\nu n}{2\pi}+\frac{\kappa\beta^2\nu^2n^2}{4\pi^2}=\frac{\sqrt{(1-p)\,p\,\nu^2\Gamma}}{4\pi}+\frac{p\,\nu^2\Gamma}{8\pi^2},\qquad \Gamma=\frac{\kappa sW}q .
```

**Comparison with the weight.** Let $\lambda=\min\lbrace1,M_j/q\rbrace$. We show $p\Gamma\ge\lambda A_j/66$. Since $K-1\ge K/2$, $\lambda q\le M_j$ and $\lambda K\le M_j$, we have $\kappa\ge\lambda Kq/(2M_j)$, and hence $\Gamma\ge\lambda sG_j/2$.

- If $p=L\varepsilon/2$, then $p\Gamma\ge\lambda Ls\varepsilon G_j/4\ge\lambda\varepsilon d_jG_j/8$.
- If $p=1/11$ and $s=q$, then $\Gamma=\kappa W\ge WK/2=\Pi_j/2$, because $q>M_j/2\ge K/2$, and $p\Gamma\ge\Pi_j/22$.
- If $p=1/11$ and $s=\lfloor d_j/2\rfloor$, then $s\ge d_j/3$, and $p\Gamma\ge\lambda d_jG_j/66\ge\lambda\varepsilon d_jG_j/66$.

With $\mu=\nu^2\lambda$ and $1-p\ge10/11$ the bound on $D(S)$ yields in all cases

```math
\Delta\ge\frac{\sqrt{10/11}}{4\pi\sqrt{66}}\sqrt{\mu A_j}+\frac{\mu A_j}{66\cdot8\pi^2}\ge0.009\sqrt{\mu A_j}+0.00019\,\mu A_j .
```

In the first version $\mu=\min\lbrace1,M_j/\ell_j\rbrace$. In the second one $\mu=\min\lbrace1/4,M_j/(8H_j)\rbrace$, because $K\le M_j$. The version with the larger $\mu$ proves Theorem 1(b). ∎

**Proof of Theorem 2(b) and (c).** Let $A_j=A$. If $\ell_j\le M_j$, then $\rho_j=1$, and Theorem 1(b) gives part (b). If $\ell_j>M_j$, then $j\lt m$. In this case $H_j\le(m-j)M_j$ gives $M_j/(8H_j)\ge1/(8(m-j))$, and 1/4 is larger than this number. Hence $\rho_j\ge\rho$, and Theorem 1(b) gives part (c). ∎

**The error in other families and for single outcomes.** The records of the example have errors of at most $\varepsilon$ for every other division of the events into families, and for the merged history. If event $j$ is among the earlier events of the family of $i>j$, the outcome of $P^i$ differs from 0 with a probability of at most $p/L$, because the weight of the state on $\eta\otimes\mathbb C^q$ is then at most $p/L$.

In the example every event of the second family has one certain outcome when this family is considered alone. This can be avoided. Both theorems remain true, with smaller constants in the lower bounds, if the error is required to be at most $\varepsilon$ for every single outcome of positive probability. The upper bounds apply since the mean error is then at most $\varepsilon$. For the lower bounds take the example with $p=\min\lbrace1/11,L\varepsilon/4\rbrace$, multiply the state by $1/\sqrt2$, and add an orthogonal component of weight 1/2 in the space $\mathbb C^{d_1}\otimes\dots\otimes\mathbb C^{d_m}$. In this component every event and its record read the corresponding factor in a fixed basis in which the state is uniform, and the last test has the outcome 0. All outcomes of event $i$ then have a probability of at least $1/(2d_i)$. The error of event $j$, given one of its outcomes, is at most $4p/L\le\varepsilon$. Both families remain exactly consistent, and $\Delta$ is at least half of the bound on $D(S)$ above. Titov used such an additional component in the work cited next.

## What was known before

- **Two outcomes per event.** [Denis Titov, PCR-5060](https://github.com/OpenRSI-Foundation/physics-commons/issues/5060) found the order $\sqrt{2^m\varepsilon}+2^m\varepsilon$ and showed that a yes-no test already attains it. Titov also treated different errors, measured in the merged history. Our lower bound uses two devices of [Titov's proof](https://github.com/DTitovAI/physics-commons-research/blob/f94c58e162b78e5370866eb8f3c48b0e0281fb2f/pc-14213-persistent-records/proof.md): a state that provides a large reference amplitude, and mutually unbiased bases for the events.
- **One event.** For a single event with $d$ outcomes and any last test, [Titov, PCR-2818](https://github.com/OpenRSI-Foundation/physics-commons/issues/2818) proves for a record with an error equal to $\varepsilon$ the bound $2\sqrt{(d-1)\varepsilon(1-\varepsilon)}+(d-2)\varepsilon$ and shows that the order $\sqrt{d\varepsilon}$ is attained for small $d\varepsilon$.
- **Two events with two outcomes and a yes-no test.** [Titov, PCR-4242](https://github.com/OpenRSI-Foundation/physics-commons/issues/4242) determined the exact maximum if the error of the second record is measured after the first event. It is $\sqrt{5\varepsilon}+O(\varepsilon)$ for equal errors $\varepsilon$.
- **Fixed numbers of outcomes.** [Bo Chen, PCR-4172](https://github.com/OpenRSI-Foundation/physics-commons/issues/4172) classified the patterns of undisturbed records for which the largest violation is of order 1, $\sqrt\varepsilon$ or $\varepsilon$, and used the dilation of Lemma 1 for the same purpose.
- **Arbitrary numbers of outcomes.** [The neighbouring note](README.md) has the order $\sqrt{N\varepsilon}+N\varepsilon$ with examples in which the last test has more than $N$ outcomes.
- **Sums over strings.** Lemma 2 is a variant of known bounds for Schur multipliers, the maps that multiply each block of a matrix by a given number. The case $r=2$ follows from Lemma 2.5 of [Davidson and Donsig](https://arxiv.org/abs/math/0506073) together with their Theorem 1.1, which carries the bound from numbers to blocks. For $r>2$, [Juschenko, Todorov and Turowska](https://arxiv.org/abs/math/0701645) characterize the norm of multidimensional Schur multipliers by factorizations (their Theorem 3.4), and the proof above uses such a factorization. We have not found the bound for $r>2$ in the literature.
- **Records and consistency.** [Gell-Mann and Hartle](https://arxiv.org/abs/gr-qc/9509054) show that the past remains permanent if later parts of a history are drawn from operators that commute with its records on the branch vectors. Conditions (i) and (ii) are stronger, since the commutators vanish as operators. [Dowker and Halliwell](https://doi.org/10.1103/PhysRevD.46.1580) and [McElwaine](https://doi.org/10.1103/PhysRevA.53.2021) quantify approximate consistency by conditions on a single set of histories, which here is the merged history.

To our knowledge the dependence on $K$ and on the sequence of the numbers $d_j$, up to the factor $\rho$, is new, as are examples for every $K$ with a single imperfect record and the upper bound with different errors beyond events with two outcomes.

## What it says about level-indexed repair

No measurement on the repair law enters this note. [The journal rule](../../SPEC.md) appends entries, and questions about the written entries of one and the same history have an exact common refinement, as the [neighbouring note](README.md#what-follows-on-level-indexed-repair) explains. The theorems here concern quantum records with errors. To use them on the law one first needs the projections, the state and the evolution of an effective quantum description for named observers. Then one reading per question has to be taken. On histories in which only the questions of one family are asked, compare the outcome of event $j$ with its stored entry, read at the end of the run, and count how often they differ. This estimates $\varepsilon_j$. Repeat the reading with later questions added or left out. A change of its statistics would show that condition (ii) fails. For condition (i), make projective readings of two stored entries in both orders. A change of their joint statistics would show that it fails. Unchanged statistics on these runs do not prove that the operators commute.

## What is open

1. Theorem 2 gives the largest violation up to a factor of the order $1/\rho\le8m$. An absolute constant cannot take the place of $\rho$. [A later note](ALPHABETS.md) shows this for the numbers $a$ and then $(a,a+1)$ repeated $r$ times, the last test included. For $a\ge4$ and sufficiently large $r$ the largest violation there has the order $\sqrt{N\varepsilon/a}+N\varepsilon/a$, while the largest $A_j$ is $N\varepsilon$. The best factor for a given list is open, and so is whether the loss can grow with $m$ as far as $1/\rho\le8m$ allows. Our example needs strings of measurements for which Lemma 2 is attained up to a constant. Lemma 3 provides them if the least common multiple or the sum of the numbers $d_{j+1},\dots,d_m$ is at most a constant times $M_j$.
2. The optimal constants are unknown in general.
3. The theorems concern the worst case. The violation for a particular or a typical system can be much smaller.
4. For records that are protected against some of the later events only, Chen determined the possible powers of $\varepsilon$ for fixed numbers of outcomes. The dependence on the numbers of outcomes is open in these cases.

Run `python3 -IBS unequal.py`. [The program](unequal.py) checks the inequalities between the numbers of outcomes in exact arithmetic, tests Lemma 2 on random measurements and the explicit bound on random experiments with unsharp records, builds both versions of the example, and confirms the violation 1/2 for records that do not commute with each other. As a control, the constant 66 in the comparison with $A_j$ is attained and 65 fails.

The proofs were checked by independent readings with AI tools. Review by people is still to come.

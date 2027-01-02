# How often must a relay succeed when it joins many sources?

**2 January 2027 · Conditional theorem, standard mathematics.** Continues [Which trials can a relay select?](BILOCAL.md), the note on two sources for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/). Posted there as [issue 21241](https://github.com/OpenRSI-Foundation/physics-commons/issues/21241).

Several laboratories each share their own source with one relay. The sources are independent of each other. On every attempt each outer laboratory chooses one of **two settings** and records one of **two outcomes**, a sign. The relay has **no setting** and records one label from a finite list. One of the labels can be a failure. A relay that sees all sources can select attempts on which independent classical sources look correlated. How often must it succeed before the compared books can exclude independent classical sources?

For $n$ quantum sources the answer concerns the *full correlations*. These are the frequencies of the labels and the mean product of all outer signs together with each label. Suppose that the relay fails independently of everything else and succeeds on a fraction of at most $2^{-n/2}$ of the attempts. Then the full correlations have a model with independent classical sources exactly when they have a model with shared classical randomness. For every $n\ne3$ this fraction cannot be raised. For three sources it can be raised to $4/9$ if the product of the outer signs has mean zero when the relay is ignored ([proof](THREE_SOURCES.md)).

**Example with four sources.** Each source emits the pair $(|00\rangle+|11\rangle)/\sqrt2$. With the Pauli matrices $X$ and $Z$, each outer laboratory measures $(X+Z)/\sqrt2$ at setting 0 and $(X-Z)/\sqrt2$ at setting 1. The relay measures the two commuting products $X\otimes X\otimes X\otimes X$ and $Z\otimes Z\otimes Z\otimes Z$ and reports their signs $\beta$ and $\gamma$. All four reports are equally frequent. Given the report, the product of the four outer signs has mean $(\beta+\gamma)/4$ if an even number of laboratories chose setting 1. It has mean $(\beta-\gamma)/4$ if this number is odd. Given the report, products of one, two or three different outer signs have mean zero. Now let the relay fail independently of everything else, with a separate failure label. At the success rate $1/4$ four independent classical sources with two fair bits each reproduce the complete table. Above $1/4$ no independent classical sources do. Shared classical randomness reproduces the table at every rate.

**What this note adds.** [The note on two sources](BILOCAL.md) has a necessary product bound for every table with $n=2$, an exact test for unbiased tables, two success thresholds, a statistical test and a finite decision procedure for biased rational tables. New here are

* any number $n\ge2$ of independent sources;
* Theorem 1, a necessary and sufficient criterion for the full correlations without an assumption on the outer means, also for $n=2$;
* Theorem 3, a formula with entropies for the critical success rate of the full correlations, for a relay that fails without information and under condition (b) and $M=0$ below;
* Theorem 4, the bound $2^{-n/2}$ for the full correlations of quantum sources and a relay that fails without information.

Theorem 2 extends the exact test for unbiased tables from two sources to $n$ sources. The test consists of $M=0$ together with conditions (b) and (c) below.

## What the observers record and compare

Let $n\ge2$. The laboratories give each attempt an identifier before the relay reports, and they keep every attempt. Outer laboratory $i$ chooses $x_{i}\in\lbrace0,1\rbrace$ and records $a_{i}\in\lbrace1,-1\rbrace$. The relay records $b$ from a finite set. Write $x=(x_{1},\ldots,x_{n})$ and $a=(a_{1},\ldots,a_{n})$. The compared books give the table $P(a,b\mid x)$, also called the correlation.

The table is **n-local** if there are independent random variables $\lambda_{1},\ldots,\lambda_{n}$ with distributions $\rho_{i}$ and response functions $P_{i}$ and $Q$ such that

```math
P(a,b\mid x)=\int\prod_{i=1}^{n}\rho_i(d\lambda_i)\,P_i(a_i\mid x_i,\lambda_i)\;Q(b\mid\lambda_1,\ldots,\lambda_n).
```

It is **local** if the same holds with an arbitrary joint distribution of the $\lambda_{i}$. For $n=2$ the first property is called bilocal in the note on two sources. Only tables without signalling are considered here. This means that the distribution of the outcomes of any group of parties, with or without the relay, does not depend on the settings of the others. Local tables have this property. In particular the frequency $P(b)$ of a label does not depend on the settings. Define

```math
E_b(x)=\sum_a a_1a_2\cdots a_n\,P(a,b\mid x).
```

The chance of the label is included in this number. Given the label and the settings, $E_{b}(x)/P(b)$ is the prediction for the mean product of the outer signs, which no outer laboratory can read alone. The numbers $P(b)$ and $E_{b}(x)$ are the **full correlations**. They are called $n$-local, or local, if they belong to some $n$-local, or local, table. For $t\in\lbrace0,1\rbrace^{n}$ put $t\cdot x=\sum_{i}t_{i}x_{i}$ and

```math
\hat E_b(t)=2^{-n}\sum_x(-1)^{t\cdot x}E_b(x),\qquad
E_b(x)=\sum_t(-1)^{t\cdot x}\hat E_b(t),
```

```math
L(t)=\sum_b|\hat E_b(t)|,\qquad M(t)=\sum_b\hat E_b(t).
```

Clearly $|M|\le L$. The function $M$ contains the mean product of the outer signs when the relay is ignored.

A table is **unbiased** if, for every label with $P(b) > 0$ and every $x$, the product of the outcomes of any nonempty proper subset of the outer laboratories has mean zero given $b$. Equivalently,

```math
P(a,b\mid x)=2^{-n}\bigl[P(b)+a_1\cdots a_n\,E_b(x)\bigr].
```

Summing over $b$ shows what $M=0$ means for an unbiased table. It holds exactly when the outer laboratories are independent when the relay is ignored.

## The criterion

**Theorem 1.** Full correlations $P(b)$ and $E_{b}(x)$ are $n$-local if and only if the following three conditions hold.

* **(a)** There are functions $A_{1},\ldots,A_{n}$ on $\lbrace0,1\rbrace$ with $M(t)=\prod_{i}A_{i}(t_{i})$ for all $t$.
* **(b)** $\sum_{t}|\hat E_{b}(t)|\le P(b)$ for every $b$.
* **(c)** There are probability distributions $p_{1},\ldots,p_{n}$ on $\lbrace0,1\rbrace$ with $L(t)\le\prod_{i}p_{i}(t_{i})$ for all $t$.

**Proof that the conditions are necessary.** Include any randomness of the response of laboratory $i$ in $\lambda_{i}$. Then $a_{i}$ is a function of $x_{i}$ and $\lambda_{i}$. A function of one bit with values $\pm1$ has the form

```math
a_i=r_i(-1)^{t_ix_i},\qquad r_i\in\{1,-1\},\quad t_i\in\{0,1\}.
```

Call $r_{i}$ the sign and $t_{i}$ the type. Both are functions of $\lambda_{i}$, so the $n$ pairs are independent. Let $r$ be the product of the signs, let $\tau=(t_{1},\ldots,t_{n})$ be the list of types, and let $1_{b}$ indicate the label. Then $E_{b}(x)$ is the mean of $r(-1)^{\tau\cdot x}1_{b}$, and therefore

```math
\hat E_b(t)=\mathbb E\bigl[\,r\,1_{\{\tau=t\}}\,1_b\bigr].
```

Call this the mass formula. Summing its absolute values over $t$ gives (b). Summing them over $b$ gives (c) with $p_{i}$ the distribution of $t_{i}$. Summing the formula itself over $b$ gives (a), where $A_{i}(s)$ is the mean of $r_{i}$ on the event that $t_{i}=s$ and zero elsewhere.

**Proof that they suffice.** Write $p(t)=\prod_{i}p_{i}(t_{i})$. First choose the functions in (a) such that

```math
|A_i(s)|\le p_i(s)\qquad\text{for all }i,s.
```

If $M=0$ take $A_{i}=0$. Otherwise no $A_{i}$ vanishes identically. If $p_{i}(s)=0$, then (c) and $|M|\le L$ give $M(t)=0$ whenever $t_{i}=s$, and therefore $A_{i}(s)=0$. Let $\kappa_{i} > 0$ be the maximum of $|A_{i}(s)|/p_{i}(s)$ over the $s$ with $p_{i}(s) > 0$. The product $\kappa_{1}\cdots\kappa_{n}$ is the maximum of $|M(t)|/p(t)$ and is at most 1. Multiply each $A_{i}$ by $(\kappa_{1}\cdots\kappa_{n})^{1/n}/\kappa_{i}$. This leaves the product of the functions unchanged and gives the stated bound.

Next choose numbers $w_{b}(t)\ge|\hat E_{b}(t)|$ with

```math
\sum_tw_b(t)=P(b),\qquad\sum_bw_b(t)=p(t).
```

By (b) and (c) the deficits $d_{b}=P(b)-\sum_{t}|\hat E_{b}(t)|$ and $e(t)=p(t)-L(t)$ are nonnegative. Both lists have the sum $D=1-\sum_{b,t}|\hat E_{b}(t)|$. If $D=0$ take $w_{b}(t)=|\hat E_{b}(t)|$. Otherwise take $w_{b}(t)=|\hat E_{b}(t)|+d_{b}e(t)/D$.

Source $i$ emits the pair $(r_{i},t_{i})$ with probability $[p_{i}(t_{i})+r_{i}A_{i}(t_{i})]/2$, independently of the other sources. Laboratory $i$ answers $r_{i}(-1)^{t_{i}x_{i}}$. Expanding the product over $i$ and summing over the signs with a fixed product gives

```math
\Pr[r=\sigma,\;\tau=t]=\tfrac12\bigl[p(t)+\sigma M(t)\bigr],\qquad\sigma=\pm1.
```

The relay receives all pairs and reports $b$ with probability

```math
Q(b\mid r,t)=\frac{w_b(t)+r\,\hat E_b(t)}{p(t)+r\,M(t)}
```

if the denominator is positive, and with an arbitrary distribution otherwise. The numerators are nonnegative and add up to the denominator. If the denominator vanishes, all numerators vanish. Hence the event that the product of the signs is $\sigma$, the types are $t$ and the label is $b$ has probability $[w_{b}(t)+\sigma\hat E_{b}(t)]/2$. Summing over $\sigma$ and $t$ gives $P(b)$. The mean in the mass formula is $\hat E_{b}(t)$. The model has the prescribed full correlations. ∎

The model uses two classical bits per source. If (a), (b) and (c) hold, whoever collects the books cannot distinguish the full correlations from those of $n$ independent pairs of bits.

**Shared randomness.** Full correlations are local if and only if (b) holds. The mass formula holds for dependent sources as well and gives (b). Conversely, draw $b$ with probability $P(b)$. Given $b$, draw $t$ with probability $|\hat E_{b}(t)|/P(b)$ and fair signs $r_{i}$ whose product is the sign of $\hat E_{b}(t)$. In the remaining cases use any $t$ and independent fair signs. Thus (a) and (c) express the independence of the sources.

**Theorem 2.** An unbiased correlation $P$ is $n$-local if and only if $M=0$ and conditions (b) and (c) of Theorem 1 hold. It is local if and only if (b) holds.

**Proof.** If $P$ is $n$-local, the outer laboratories are independent when the relay is ignored. So $\sum_{b}E_{b}(x)$ is the product of the means of the $a_{i}$. These vanish because $P$ is unbiased, and $M=0$. Theorem 1 gives (b) and (c). Conversely let $M=0$ and let (b) and (c) hold. The model above has $A_{i}=0$. Its signs are fair, independent of each other and independent of the types. The relay uses the signs only through their product $r$. For a nonempty proper subset $S$ of the outer laboratories

```math
\mathbb E\Bigl[\prod_{i\in S}a_i\,1_b\Bigr]
=\sum_t\prod_{i\in S}(-1)^{t_ix_i}\,2^{-n}\sum_{r_1,\ldots,r_n}\prod_{i\in S}r_i\,\bigl[w_b(t)+r\,\hat E_b(t)\bigr]=0,
```

since the product of the signs in $S$ and the product of the signs outside $S$ both have sum zero. The model is unbiased and has the full correlations of $P$. Two unbiased tables with the same full correlations are equal. The model with shared randomness above is unbiased by the same argument, which gives the second statement. ∎

**Condition (a) cannot replace $M=0$ here.** Let $n=2$, let the relay always report the same label, and let both laboratories answer with one shared fair coin. The table is unbiased. Conditions (a), (b) and (c) hold with $M(0,0)=1$. The outer laboratories are dependent, so the table is not 2-local.

**Zero means of the single signs are too weak for $n\ge3$.** Let laboratories 1 and 2 share with the relay an unbiased table that is not 2-local, and let every other laboratory toss a fair coin. Then all $E_{b}$ vanish, so $M=0$ and (b) and (c) hold. The complete table is not $n$-local, since laboratories 1 and 2 and the relay would then have a 2-local model.

## A relay that fails

Let $P$ be a table and $0 < \eta\le1$. The relay **succeeds at rate $\eta$ and fails without information** if the recorded table is

```math
P_\eta(a,b\mid x)=\eta\,P(a,b\mid x),\qquad
P_\eta(a,\varnothing\mid x)=(1-\eta)\sum_bP(a,b\mid x),
```

where $\varnothing$ is an additional label. The failure is independent of everything else. A competing $n$-local model may use the variables of all sources to decide when the relay fails.

The Fourier coefficients of $P_{\eta}$ are $\eta\hat E_{b}$ and, for the failure, $(1-\eta)M$. Condition (b) for $P$ implies $\sum_{t}|M(t)|\le1$. Hence (a) and (b) hold for $P_{\eta}$ if and only if they hold for $P$. Condition (c) becomes

```math
\eta L(t)+(1-\eta)|M(t)|\le\prod_ip_i(t_i)\qquad\text{for all }t.
```

The left side does not decrease with $\eta$, since $|M|\le L$.

**There is one critical rate.** Let (a) and (b) hold. Then some $\eta > 0$ satisfies the last condition. Indeed $\prod_{i}\sum_{s}|A_{i}(s)|=\sum_{t}|M(t)|\le1$. If this number is less than 1, the $A_{i}$ can be chosen with $\sum_{s}|A_{i}(s)| < 1$ for every $i$. There are distributions with $p_{i}(s) > |A_{i}(s)|$ for all $i$ and $s$. Their product exceeds $|M|$ everywhere, and small $\eta$ are allowed. If the number is 1, then $L=|M|$ by (b), the $A_{i}$ can be chosen with $\sum_{s}|A_{i}(s)|=1$, and $p_{i}=|A_{i}|$ works for every $\eta$. The set of admissible $\eta\in[0,1]$ and $p$ is compact. So there is a critical success rate $\eta_{\ast}\in(0,1]$ such that the full correlations of $P_{\eta}$ are $n$-local exactly for $\eta\le\eta_{\ast}$.

For a probability distribution $\nu$ on $\lbrace0,1\rbrace^{n}$ with marginals $\nu_{1},\ldots,\nu_{n}$ and Shannon entropy $H$ let

```math
T(\nu)=\sum_iH(\nu_i)-H(\nu),\qquad
D(\nu\Vert L)=\sum_t\nu(t)\log\frac{\nu(t)}{L(t)}
```

be its total correlation and its relative entropy with respect to $L$. Put $D(\nu\Vert L)=\infty$ if $\nu(t) > 0=L(t)$ for some $t$.

**Theorem 3.** Let the relay succeed at rate $\eta$ and fail without information. Let (b) hold for $P$ and let $M=0$ and $L\ne0$. Then the full correlations of $P_{\eta}$ are $n$-local if and only if $\eta\le\eta_{\ast}$, where $\eta_{\ast}=\min\lbrace1,\eta_{0}\rbrace$ and

```math
\eta_0=\max_{p_1,\ldots,p_n}\;\min_{t:\,L(t)>0}\frac{\prod_ip_i(t_i)}{L(t)}
=\exp\Bigl(-\max_\nu\bigl[T(\nu)-D(\nu\Vert L)\bigr]\Bigr).
```

Moreover $\eta_{\ast}\ge2^{1-n}$, and equality occurs for every $n\ge2$. If $P$ is unbiased, the same holds for the complete table $P_{\eta}$.

**Proof.** For $M=0$ the condition on $\eta$ reads $\eta L\le\prod_{i}p_{i}$. This is the first expression. If $P$ is unbiased, so is $P_{\eta}$, and Theorem 2 applies.

For distributions $p_{i}$ with positive entries and $\nu$ supported where $L > 0$ consider

```math
f(p,\nu)=\sum_t\nu(t)\Bigl[\sum_i\log p_i(t_i)-\log L(t)\Bigr].
```

By continuity $\log\eta_{0}=\sup_{p}\min_{\nu}f(p,\nu)$. The function is concave and continuous in $p$, affine and continuous in $\nu$, and the set of all $\nu$ is compact. By [Sion's theorem](https://doi.org/10.2140/pjm.1958.8.171) supremum and minimum can be exchanged. For fixed $\nu$ the best choice is $p_{i}=\nu_{i}$, so the supremum of the first part is $-\sum_{i}H(\nu_{i})$. Since $-\sum_{t}\nu(t)\log L(t)=D(\nu\Vert L)+H(\nu)$, this gives $\log\eta_{0}=\min_{\nu}[D(\nu\Vert L)-T(\nu)]$.

For the lower bound let $L_{i}(s)$ be the sum of $L(t)$ over all $t$ with $t_{i}=s$. By (b) we have $L_{i}(0)+L_{i}(1)\le1$. Concavity gives $c_{i}=L_{i}(0)^{1/n}+L_{i}(1)^{1/n}\le2^{1-1/n}$. The choice $p_{i}(s)=L_{i}(s)^{1/n}/c_{i}$ yields

```math
\prod_ip_i(t_i)\ge2^{1-n}\prod_iL_i(t_i)^{1/n}\ge2^{1-n}L(t),
```

since $L(t)\le L_{i}(t_{i})$ for every $i$.

For equality let $b=(\beta,\gamma)$ be one of four pairs of signs with probability $1/4$ each. Let $\hat E_{b}(0,\ldots,0)=\beta/8$ and $\hat E_{b}(1,\ldots,1)=\gamma/8$, with all other coefficients zero. This defines an unbiased table with $M=0$ that satisfies (b), and $L(0,\ldots,0)=L(1,\ldots,1)=1/2$. If $\eta L\le\prod_{i}p_{i}$, multiply the inequalities for these two lists. The result $\eta^{2}/4\le\prod_{i}p_{i}(0)p_{i}(1)\le4^{-n}$ gives $\eta\le2^{1-n}$. ∎

**How to certify a rate.** Let the conditions of Theorem 3 hold and let $\nu$ have the marginals $p_{i}$. Suppose that $L(t) > 0$ wherever $\nu(t) > 0$, that the ratio $\prod_{i}p_{i}(t_{i})/L(t)$ equals a number $c$ there, and that it is at least $c$ wherever $L(t) > 0$. Then $\eta_{0}=c$. The first expression in Theorem 3 gives $\eta_{0}\ge c$. The second gives $\eta_{0}\le c$, because $D(\nu\Vert L)-T(\nu)$ is the mean of the logarithm of this ratio under $\nu$. In the four-source example $p_{i}=(1/2,1/2)$ and the fair mixture of $0000$ and $1111$ certify $1/4$. In the [asymmetric example with two sources](BILOCAL.md#two-success-thresholds) the weights $16/25$, $244/1025$, $0$ and $5/41$ on $00$, $01$, $10$ and $11$ certify $39/41$.

**Corollary.** Let $P$ be an unbiased local correlation with $M=0$. Let $\tilde P_{\eta}$ be the table that results if the relay, when it fails, reports one of the ordinary labels, drawn from a fixed distribution independently of everything else. Then $\tilde P_{\eta}$ is $n$-local if and only if $P_{\eta}$ is $n$-local.

**Proof.** Since $M=0$, the Fourier coefficients of $\tilde P_{\eta}$ are $\eta\hat E_{b}$. So $\tilde P_{\eta}$ is unbiased, its function $L$ is that of $P_{\eta}$, and its $M$ vanishes. Condition (b) holds for $P$ and therefore for both tables. Theorem 2 gives the claim. ∎

**With biased outcomes the failure label can matter.** If $P_{\eta}$ is $n$-local, so is the table after any such replacement, since the relay can apply the rule to its own label. The converse can fail for the full correlations. Let two sources each emit $\cos\frac{\pi}{8}|00\rangle+\sin\frac{\pi}{8}|11\rangle$. The relay measures $Z\otimes Z$ and $X\otimes X$ with signs $\beta$ and $\gamma$, and both outer laboratories measure $(\sqrt3Z\pm X)/2$. Then

```math
P(\beta,\gamma)=\tfrac14\bigl(1+\tfrac12\beta\bigr),\qquad
\hat E_{\beta\gamma}(0,0)=\tfrac3{16}\bigl(\beta+\tfrac12\bigr),\qquad
\hat E_{\beta\gamma}(1,1)=\tfrac1{32}\gamma,
```

and the other coefficients vanish. Condition (b) holds. With the failure kept, the left side of (c) has the entries $3(1+\eta)/8$ and $\eta/8$ at $(0,0)$ and $(1,1)$.

**Two entries.** If all other entries vanish, entries $\ell$ at $(0,0)$ and $m$ at $(1,1)$ lie below a product distribution exactly when $\sqrt{\ell}+\sqrt{m}\le1$. This is necessary because $\sqrt{p_{1}(0)p_{2}(0)}+\sqrt{p_{1}(1)p_{2}(1)}\le1$, and it suffices because $p_{1}$ and $p_{2}$ can be equal.

So the critical rate in the example is $1/2$. If the relay replaces a failure by one of its four labels with probability $1/4$ each, the entries are $\frac34\max\lbrace\eta,\frac12\rbrace$ and $\eta/8$. The critical rate for the full correlations rises to $\frac{8}{25}(7-2\sqrt6)$, about $0.672$.

## Quantum sources

Source $i$ emits a state $\rho_{i}$ on $\mathcal H_{i}\otimes\mathcal K_{i}$. Outer laboratory $i$ performs one of two measurements with outcomes $\pm1$ on $\mathcal H_{i}$. The relay measures a positive operator-valued measure with elements $B_{b}$ on the product of all $\mathcal K_{i}$. The sources, these measurements and the relay form a quantum star network. Write $I$ for the identity and $C^{+}$ and $C^{-}$ for the positive and negative parts of a self-adjoint trace class operator $C=C^{+}-C^{-}$.

**Lemma 1.** Let $\rho$ be a state on $\mathcal H\otimes\mathcal K$ and let $A_{0}$ and $A_{1}$ be self-adjoint operators on $\mathcal H$ with $-I\le A_{x}\le I$. Put $O_{s}=[A_{0}+(-1)^{s}A_{1}]/2$ and let $\sigma_{s}$ be the partial trace over $\mathcal H$ of $\rho(O_{s}\otimes I)$, for $s=0,1$. Let $u_{s}=\mathrm{Tr}\sigma_{s}^{+}$ and $v_{s}=\mathrm{Tr}\sigma_{s}^{-}$. Then

```math
\sqrt{u_0^2+v_0^2}+\sqrt{u_1^2+v_1^2}\le1.
```

**Proof.** We can assume $A_{0}^{2}=A_{1}^{2}=I$. Otherwise replace $\mathcal H$ by $\mathcal H\otimes\mathbb C^{2}$, $\rho$ by $\rho\otimes|0\rangle\langle0|$, and $A_{x}$ by the self-adjoint unitary operator with the block matrix

```math
\begin{pmatrix}A_x&(I-A_x^2)^{1/2}\\(I-A_x^2)^{1/2}&-A_x\end{pmatrix}.
```

This leaves $\sigma_{0}$ and $\sigma_{1}$ unchanged. Then

```math
O_0^2+O_1^2=I,\qquad O_0O_1+O_1O_0=0.
```

Let $\Pi_{s}$ be the projection onto the support of $\sigma_{s}^{+}$ and $\Pi_{s}^{\perp}=I-\Pi_{s}$. Choose angles $\theta_{s}$ such that $(u_{s},v_{s})$ is its length times $(\cos\theta_{s},\sin\theta_{s})$, and define

```math
G_s=\cos\theta_s\,\Pi_s-\sin\theta_s\,\Pi_s^\perp,\qquad
F_s=\sin\theta_s\,\Pi_s-\cos\theta_s\,\Pi_s^\perp .
```

Then $\mathrm{Tr}\sigma_{s}G_{s}=u_{s}\cos\theta_{s}+v_{s}\sin\theta_{s}$ is the length of $(u_{s},v_{s})$. So the left side of the lemma is $\mathrm{Tr}\rho K$ with $K=O_{0}\otimes G_{0}+O_{1}\otimes G_{1}$. Put also $R=O_{0}\otimes F_{0}-O_{1}\otimes F_{1}$. The two relations for $O_{0}$ and $O_{1}$ give

```math
\begin{aligned}
K^2&=O_0^2\otimes G_0^2+O_1^2\otimes G_1^2+O_0O_1\otimes[G_0,G_1],\\ R^2&=O_0^2\otimes F_0^2+O_1^2\otimes F_1^2-O_0O_1\otimes[F_0,F_1].
\end{aligned}
```

We have $G_{s}^{2}+F_{s}^{2}=I$. Moreover $G_{s}-F_{s}=(\cos\theta_{s}-\sin\theta_{s})I$ is a multiple of the identity, so the two commutators are equal. It follows that $K^{2}+R^{2}=(O_{0}^{2}+O_{1}^{2})\otimes I=I$. Hence $K^{2}\le I$ and $\mathrm{Tr}\rho K\le1$. ∎

**Lemma 2.** For $n\ge2$ and nonnegative numbers $u_{i}$ and $v_{i}$,

```math
2^{-n/2}\prod_{i=1}^n(u_i+v_i)+(1-2^{-n/2})\prod_{i=1}^n|u_i-v_i|\le\prod_{i=1}^n\sqrt{u_i^2+v_i^2}.
```

**Proof.** If $u_{i}=v_{i}=0$ for some $i$, both sides vanish. Otherwise assume $u_{i}^{2}+v_{i}^{2}=1$ by homogeneity. Put $z_{i}=(u_{i}-v_{i})^{2}/2$, a number in $[0,1/2]$. Then $(u_{i}+v_{i})^{2}/2=1-z_{i}$, and the left side is

```math
\prod_i(1-z_i)^{1/2}+(2^{n/2}-1)\prod_iz_i^{1/2}.
```

Let $z=(\prod_{i}z_{i})^{1/n}$, which also lies in $[0,1/2]$. Hölder's inequality gives $(\prod_{i}(1-z_{i}))^{1/n}+z\le1$. So the expression is at most $g(z)=(1-z)^{n/2}+(2^{n/2}-1)z^{n/2}$. For $n\ge2$ the function $g$ is convex on $[0,1/2]$, and $g(0)=g(1/2)=1$. ∎

**Theorem 4.** Let $P$ be the correlation of a quantum star network with $n\ge2$ sources. Let the relay succeed at a rate $0 < \eta\le2^{-n/2}$ and fail without information. Then the full correlations of $P_{\eta}$ are $n$-local if and only if they are local, that is, if and only if $P$ satisfies (b). If $P$ is unbiased, the same holds for the complete table $P_{\eta}$. For $n\ne3$ the constant $2^{-n/2}$ is optimal: for every $n\ne3$ and every $\eta$ with $2^{-n/2} < \eta\le1$ there is a quantum star network with $n$ sources and with an unbiased local correlation $P$ for which $P_{\eta}$ is not $n$-local.

**Proof of the first part.** Let $A_{x}$ for laboratory $i$ be the difference of its two measurement operators at setting $x$. Let $\sigma_{i,s}$, $u_{i}(s)$ and $v_{i}(s)$ be the quantities of Lemma 1 for $\rho_{i}$. Then

```math
\hat E_b(t)=\mathrm{Tr}\bigl[B_b\,\sigma_{1,t_1}\otimes\cdots\otimes\sigma_{n,t_n}\bigr].
```

The $B_{b}$ are positive and add up to $I$. So $M(t)=\prod_{i}\mathrm{Tr}\sigma_{i,t_{i}}$, which gives (a), and $L(t)$ is at most the trace norm of the tensor product:

```math
|M(t)|=\prod_i|u_i(t_i)-v_i(t_i)|,\qquad L(t)\le\prod_i\bigl[u_i(t_i)+v_i(t_i)\bigr].
```

The number $\eta L(t)+(1-\eta)|M(t)|$ does not decrease with $\eta$. For $\eta\le2^{-n/2}$ it is bounded by its value at $2^{-n/2}$. Lemma 2 bounds this value by the product over $i$ of the square roots of $u_{i}(t_{i})^{2}+v_{i}(t_{i})^{2}$. By Lemma 1 there are probability distributions $p_{i}$ with $p_{i}(s)\ge[u_{i}(s)^{2}+v_{i}(s)^{2}]^{1/2}$. So (c) holds for $P_{\eta}$. By Theorem 1 the full correlations of $P_{\eta}$ are $n$-local if and only if (b) holds for $P_{\eta}$, which is condition (b) for $P$. If $P$ is unbiased, the outer laboratories are independent with means zero when the relay is ignored. Then $M=0$, the table $P_{\eta}$ is unbiased, and Theorem 2 gives the statement on the complete table.

**Proof that the constant is optimal.** Let all sources emit $|\Phi^{+}\rangle=(|00\rangle+|11\rangle)/\sqrt2$ and let all outer laboratories measure $(X\pm Z)/\sqrt2$. Then $\sigma_{0}=2^{-3/2}X$ and $\sigma_{1}=2^{-3/2}Z$ for each source. For $t\in\lbrace0,1\rbrace^{n}$ let $S_{t}$ be the tensor product over $i$ of $X$ if $t_{i}=0$ and $Z$ if $t_{i}=1$. Two such operators commute if their lists differ in an even number of places. Use the following sets $J$ of lists. If $n$ is even, $J$ contains $0\cdots0$ and $1\cdots1$. If $n\ge5$ is odd,

```math
J=\{000\cdots0,\;011\cdots1,\;101\cdots1,\;110\cdots0\},
```

where the last $n-2$ entries of each list are equal. In both cases the operators $S_{t}$ with $t\in J$ commute, and every place takes each value in exactly half of the lists. In the odd case the product of the four operators is $I$ or $-I$. The relay measures the operators $S_{t}$ with $t\in J$ jointly.

The element $B_{b}$ of this measurement is $2^{-k}$ times a signed sum of the $2^{k}$ products of $k$ independent ones among these operators, with $k=2$ for even and $k=3$ for odd $n$. Apart from $I$ and the operators $\pm S_{t}$ with $t\in J$, these products have a factor proportional to $Y=iXZ$ at some place. Every product of observables of the outer laboratories corresponds to an operator without such a factor. Hence $P$ is unbiased, $M=0$, and $\hat E_{b}(t)=\pm2^{-n/2}P(b)$ for $t\in J$ and $0$ otherwise. Condition (b) reads $|J|2^{-n/2}\le1$. It holds for even $n$ and for odd $n\ge5$. Finally $L=2^{-n/2}$ on $J$. If $\eta L\le\prod_{i}p_{i}$, the product of these inequalities over $J$ is

```math
\bigl(\eta2^{-n/2}\bigr)^{|J|}\le\prod_i\bigl[p_i(0)p_i(1)\bigr]^{|J|/2}\le2^{-n|J|},
```

and $\eta\le2^{-n/2}$. ∎

For $n=2$ the constants of Theorems 3 and 4 agree. For $n\ge3$ the quantum constant is larger.

**Noise and missing clicks.** Let $n$ be even, let source $i$ emit $|\Phi^{+}\rangle$ with probability $v_{i}$ and the maximally mixed state otherwise, and keep the measurements of the last proof. Let outer laboratory $i$ detect with efficiency $\epsilon_{i}$, independently of everything else, and replace a missing outcome by a fair local coin. Let all $v_{i}$ and $\epsilon_{i}$ be positive. The table stays unbiased and local with $M=0$. At $0\cdots0$ and $1\cdots1$ the value of $L$ is $2^{-n/2}V$ with $V$ the product of all $v_{i}$ and $\epsilon_{i}$. Multiplying the two inequalities as before gives an upper bound, and fair types attain it. The critical rate is

```math
\eta_*=\min\Bigl\{1,\;\frac{2^{-n/2}}{V}\Bigr\}.
```

For four sources with $V=2/3$ this is $3/8$.

**Failures that carry information.** Theorem 4 assumes a failure that is independent of the incoming systems. A Bell-state analyser from linear optics without auxiliary photons identifies a Bell state on [at most half of the attempts](https://doi.org/10.1007/s003400000484) if the four Bell states are equally frequent. The usual device that reaches this bound recognizes two of the four Bell states, and its third outcome still reveals one parity. [Branciard et al.](https://arxiv.org/abs/1112.4502), section III B 2, showed that its table with two maximally entangled sources and suitable outer measurements is not 2-local.

**The assumption of quantum sources cannot be dropped.** Locality together with independent outer laboratories does not suffice in Theorem 4. For $n\ge3$ the last example in the proof of Theorem 3 has both properties, and its critical rate $2^{1-n}$ is less than $2^{-n/2}$. For $n=2$ and $M=0$ Theorem 3 gives the constant $1/2$ without quantum theory, and an example needs biased outcomes. Let $n=2$ and $0 < k < 1$. One source of shared randomness for all three parties prepares one of two cases. With probability $1-k^{2}$ the types are $(0,0)$ and the signs $(r_{1},r_{2})$ are $(1,1)$, $(1,-1)$ and $(-1,1)$ with conditional probabilities $1/(1+k)$, $k/(2+2k)$ and $k/(2+2k)$. With probability $k^{2}$ the types are $(1,1)$ and the signs are fair and independent. The outer laboratories answer with these signs and types, and the relay reports the case and $r_{1}r_{2}$. When the relay is ignored, the outer laboratories are independent with means $1-k$ at both settings. Here

```math
L=\begin{pmatrix}1-k^2&0\\0&k^2\end{pmatrix},\qquad
M=\begin{pmatrix}(1-k)^2&0\\0&0\end{pmatrix}.
```

The rule for two entries shows that the full correlations of $P_{\eta}$ are 2-local if and only if

```math
\eta(1-k^2)+(1-\eta)(1-k)^2\le\bigl(1-k\sqrt\eta\bigr)^2,
```

which is the same as $2-2\sqrt\eta-2\eta\ge k(1-3\eta)$. For $k\to0$ the critical rate tends to the solution $(3-\sqrt5)/2$ of $\eta+\sqrt\eta=1$, about $0.382$. This is less than $1/2$.

## What was known before

[Branciard, Gisin and Pironio](https://doi.org/10.1103/PhysRevLett.104.170401) introduced the question for two sources. [Branciard, Rosset, Gisin and Pironio](https://arxiv.org/abs/1112.4502) gave the deterministic strategies, the inequalities with two square roots and the threshold $1/2$ for a relay that answers at random when it fails. They left open a complete description of the 2-local set by a simple list of inequalities, and the case in which a missing detection is kept as its own outcome. This note treats that case for the relay, for full correlations and for unbiased tables in the setting above. [Tavakoli et al.](https://doi.org/10.1103/PhysRevA.90.062109) extended the setting to star networks.

Condition (b) is the inequality of [Werner and Wolf](https://doi.org/10.1103/PhysRevA.64.032112) and of [Żukowski and Brukner](https://doi.org/10.1103/PhysRevLett.88.210401), applied to each label. The necessity of (c) is close to inequalities of [Rosset et al.](https://doi.org/10.1103/PhysRevLett.116.010403) for relay measurements with two outcomes. They contain an unknown number between 0 and 1 for each source that is added. The new part is that (a), (b) and (c) together suffice for the full correlations, with any number of labels. Partial results on tightness are in Branciard et al., in Tavakoli et al. and in [a later paper on star networks](https://doi.org/10.1088/1367-2630/aa7673). For two sources and a relay with two outcomes the [thesis of Ciudad Alañón](https://hdl.handle.net/2445/210402) proves the necessity of independent outer parties and of locality given each label. It shows by counterexamples that these two conditions do not suffice. For full correlations (c) is the missing one.

[Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/17818) described the classical model at the success rate $1/2$ for ideal swapping with two sources. [Boreiri, Brunner and Sekatski](https://arxiv.org/abs/2501.14027) gave conditions under which failed attempts can be discarded. [Pozas-Kerstjens et al.](https://doi.org/10.1103/PhysRevLett.123.140503) kept the failure of an outer detector as a third outcome. Tavakoli et al. stated that the quantum value $\sqrt2$ of the inequalities for star networks is optimal for maximally entangled sources and mutually unbiased outer measurements. [Andreoli et al.](https://doi.org/10.1088/1367-2630/aa8b9b) computed the maximum for two-qubit sources and projective measurements that are separable at the relay, and [Munshi, Kumar and Pan](https://doi.org/10.1103/PhysRevA.104.042217) derived the value by sums of squares for relay measurements with two outcomes. Lemma 1 covers biased outcomes, all states and every joint measurement of the relay.

## What it says about level-indexed repair

No measurement on the [level-indexed repair law](../../SPEC.md) enters these theorems. The sources, the settings and the relay are supplied.

To use them one needs a table of matched trials from $n$ outer homes and one central home. Each outer home has its own payer, prepared independently of the others. An admission is a set of extra units given to a home during the run. On each trial every outer home gets one of two admissions, chosen independently of all preparations and of the opening of the central home, and writes one sign. The central home writes a report or a mark for a missing report. All trials are kept. The reading is the table of $P(b)$ and $E_{b}(x)$.

A run of the rule is a function of its opening and its admissions. Suppose that each sign is determined by the preparation and admission of its own home, and the report by the preparations and the central home's own opening. Then the table is $n$-local by definition, and (a), (b) and (c) hold. If the trials are independent repetitions, a violation beyond the sampling error would show that a payment or page between the homes broke this supposition, or that the preparations or admissions were not independent. This note contains no such table.

## What is open

* **Biased outcomes.** The extension of Theorem 4 to complete tables fails already for [two sources with biased signs](FLAGS.md). A [rare report](RARE.md) gives the separation for three sources, with [exact thresholds for a family](RARE_LIMIT.md) for every number of sources from three up. For two sources the sharp success rate for complete tables is [one third](THIRD.md), and [a family of two-qubit pairs](TWO_LIMIT.md) shows that no larger rate works for quantum sources. For complete tables that have a shared-randomness model and independent outer signs, the sharp rate is given for [three sources](SHARP_THREE.md) and for [four or more](FOUR_MASKS.md). For three or more independent quantum sources the sharp rate for complete tables remains open.
* **Three sources.** The best constant for $n=3$ is open. Theorem 4 gives at least $2^{-3/2}$, about $0.354$. For $M=0$ the rate $4/9$ suffices, and a quantum example shows that the best constant is below $0.447051$ ([proofs](THREE_SOURCES.md)). The following simpler example gives $8(3+\sqrt3)/81$, about $0.467$. Take three pairs $|\Phi^{+}\rangle$, outer observables $cX\pm sZ$ with $c=(\sqrt3-1)/2$ and $s^{2}=1-c^{2}$, and a relay that measures $XXX$, $XZZ$, $ZXZ$ and $ZZX$ jointly. As in the proof of Theorem 4 the table is unbiased with $M=0$. Now $L(000)=c^{3}$ and $L=cs^{2}$ at $011$, $101$ and $110$. Each of the eight labels has probability $1/8$ and $|\hat E_{b}(t)|=L(t)/8$. The four numbers $L(t)$ add up to $3c-2c^{3}=1$, so (b) holds. If $\eta L\le\prod_{i}p_{i}$, the product of the inequalities at $011$, $101$ and $110$ is $(\eta cs^{2})^{3}\le\prod_{i}p_{i}(0)p_{i}(1)^{2}\le(4/27)^{3}$. This is the stated bound on $\eta$. It is attained by $p_{i}(0)=1/3$, which also satisfies the inequality at $000$ because $4c^{2} < s^{2}$.
* **More settings.** With three or more settings per outer laboratory the decomposition into strategies is not unique, and an explicit criterion is missing. No positive success rate is safe for every number of settings. [Two quantum sources](SETTINGS.md) with $2^{d-1}$ settings per outer laboratory give a local table that is 2-local exactly up to the rate $1/d$.
* **The experiment.** The physical trial asked for in PC-011629 remains open.

Run `python3 -IBS star.py` in this directory. The [check](star.py) rebuilds complete tables from the classical models in rational arithmetic, tests the criterion, the certificates, both lemmas, random quantum networks with two sources and the example with three sources at a nearby rational angle, and confirms that controls with a larger constant, a dropped condition $M=0$ or a shared classical source fail.

The proofs were checked by independent readings with AI tools. Review by people is still to come.

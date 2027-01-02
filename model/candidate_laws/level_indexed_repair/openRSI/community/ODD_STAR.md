# A binary relay for three or more independent quantum sources

**2a · Conditional theorem for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** Match every trial by identifier before selection. The outer laboratories record individual bits, each at one of two settings independent of all sources and one another. Bob has no setting and reports a star or a circle. Independent erasure of his report gives a third label for failure. Keep every trial. An independent classical rival may choose its source priors for this table and use all source variables and private randomness at Bob to select reports and failures. Each wing uses its own source, setting and private coins.

For $n=m+1\ge3$ sources let $I_n$ be the infimum of the critical success probabilities over complete tables from independent quantum sources that admit a shared-randomness explanation before erasure. We give a family with just two reports whose critical success probabilities $C(t)$ satisfy

```math
2^{-n}\le I_n\le \lim_{t\downarrow0} C(t)
=\beta_m=(1+2^{1/m})^{-m}.
```

The lower bound is [the fixed-prior guarantee](POSITIVE.md). For three sources [the stronger lower guarantee](SHARP_THREE.md) is $(7-3\sqrt5)/2$. The upper bound here becomes $3-2\sqrt2\simeq0.171573$. For every $n\ge3$ this strictly improves [the earlier example](COMMON_COMMAND.md). Indeed its limiting rate $\lambda$ solves $\lambda^{1/n}+\lambda^{1/m}=1$. With $v=2^{1/m}$, the corresponding sum for $\beta_m$ is less than one since $1+v\lt v^{m+1}=2v$. The infimum for independent quantum targets remains open. The [binary relay for shared randomness](FOUR_MASKS.md) gives a different obstruction when the quantum preparation requirement is removed.

The idea is to compare [the two-wing score](TWO_LIMIT.md#three-necessary-products) on several sets of trials sharing the same unprimed observations. A further setting checks whether all but one of the wings give a specified primed reading together. Both the individual and the joint readings are needed. The proof also checks shared locality of the entire pre-erasure table, and gives independent classical models approaching the upper bound for this family.

## The measurements

Label the wings $1,\ldots,m$ and Charlie. Each source sends its wing and Bob one qubit each of $(|00\rangle+t^2|11\rangle)/\sqrt{1+t^4}$, with $t\gt0$ sufficiently small for fixed m. Each unprimed setting tests for $|1\rangle$, giving bit one on a hit. The primed settings at the numbered wings test for $(|0\rangle+|1\rangle)/\sqrt2$ and Charlie's tests for $(t^3|0\rangle+|1\rangle)/\sqrt{1+t^6}$. Denote the bits $x_i,x'_i,y,y'$. Only one bit at each wing is read on a trial.

Use the constants

```math
L=2^m,\qquad u=t^2,\quad a=u^2,\quad A=a^{m+1},\quad B=a^m,\quad W=1+u^3,\quad D=(1+a)^{m+1}.
```

When Bob is ignored, answers are independent. The unprimed one rates are $p=a/(1+a)$, while the primed rates are $1/2$ at the numbered wings and $pQ$ at Charlie, $Q=(1+u)/W$.

Write $|K,y\rangle$ for a basis word with **zeros** on $K\subseteq[m]$, ones at the other numbered positions and Charlie bit y. For $|K|\ge2$ let $c_K$ be one for odd size and zero for even size, then subtract one if K contains wing one. Let $\mathcal C$ collect the sets with $c_K\ne0$. Take the following columns at Bob.

```math
\begin{aligned} v_0&=|\varnothing,1\rangle,\\ v_1&=\sum_{K\ni1}u^{|K|-1}|K,1\rangle+t|\varnothing,0\rangle,\\ v_j&=|\lbrace j\rbrace ,1\rangle+t|\varnothing,0\rangle &&(2\le j\le m),\\ w_K&=L t u^{|K|-1}c_K |K,1\rangle+L^{-1}|\varnothing,0\rangle &&(K\in\mathcal C). \end{aligned}
```

Let V have these columns. Use the star effect $\omega VV^*$ with $\omega=(1+2Lt)^{-2}$, and its complement for the circle. At zero the $v$ columns are orthonormal and the $w$ columns use an orthogonal direction with total squared length $|\mathcal C|/L^2\le1$. Thus $\Vert V(0)\Vert \le1$. For small positive t the squared Frobenius norm of the change is

```math
m\,u+(1+u^2)^{m-1}-1+L^2u\sum_{K\in\mathcal C}u^{2|K|-2}
=mt^2+O(t^4)\le(2Lt)^2 .
```

This proves positivity of the complement.

## The probabilities that constrain the relay

Use masses in units of $\omega/D$ for the star. Contracting a column with the independent pairs multiplies its coefficient at $|K,y\rangle$ by $u^{m-|K|+y}$. Thus $v_0$ gives $\sqrt A|\varnothing,1\rangle$, every term with Charlie bit one in $v_1,\ldots,v_m$ has amplitude $\sqrt B$, and the corresponding term of $w_K$ has amplitude $Lt c_K\sqrt B$. All terms with Charlie bit zero are at $|\varnothing,0\rangle$, with total squared amplitude

```math
C_0=B(m\,u+|\mathcal C|/L^2).
```

For each i require all other numbered wings to give one at their unprimed settings. Look at the star masses for two ones at the remaining settings.

| Pair | $x_i y$ | $x_i y'$ | $x'_i y$ | $x'_i y'$ |
|---|---:|---:|---:|---:|
| Mass | $A$ | $H=(A+u^3C_0)/W$ | $J=(A+B)/2$ | $K_{\ast}=(3A+B+u^3C_0)/(2W)$ |

Only $v_i$ interferes in the last column, contributing an extra $2A$ to its numerator. The mass of $x_i=y=0$ is zero here. Put

```math
d=H+J-K_{\ast}=\frac{u^3(A+B+C_0)}{2W}=o(A).
```

Another comparison uses unprimed $x_1,y$ and all other wings primed. The star mass with $x_1=0,y=1$ and any $x'_j=0$ for $j\ge2$ is at most

```math
E=L^2uB\,|\lbrace K\in\mathcal C:1\in K\rbrace |=o(B).
```

Indeed $v_1$ on $x_1=0,y=1$ prepares the positive primed eigenstate at every other wing. Only the indicated $w_K$ can give exceptions.

Include private coins in the classical lists of answers. For each i the zero-or-one score

```math
F_i=x_i y'+x'_i y-x'_i y'+(1-x_i)(1-y)
```

has mass d with the star and all other numbered unprimed bits one, before erasure. This follows from the four measured pairs and the zero cell, since the relay never reads the settings. At $F_i=0$, the three events in the first three columns force list pairs $(10,10),(11,01),(01,11)$ respectively, in unprimed then primed order. This is checked on sixteen bit strings.

* All numbered unprimed ones with $y=1$ therefore force every numbered list and Charlie to be $10$, apart from mass at most $md$.
* All numbered unprimed ones with $y'=1$ force all numbered lists $11$ and Charlie $01$, apart from at most $md$.
* In the third column for $i=1$, the score forces list $01$ at wing one and $11$ at Charlie apart from mass at most d. The extra test with bound E forces all the other numbered lists to be $11$, apart from at most E more.

Let $pr_i,ps$ be the independent classical prior probabilities of list $11$ at the numbered wings and Charlie. Write $R=\prod_{i=2}^m r_i$, $S=\prod_{i=2}^m(1-r_i)$ and

```math
b=\min\left\lbrace 1-md/A,\ (H-md)/A,\ \frac{2(J-d-E)}{B(1+a)}\right\rbrace \longrightarrow1.
```

Independence bounds each retained mass by the corresponding prior product. Use $p^{m+1}D=A$, $p^m D=B(1+a)$ and $\Pr_1(01)=1/2-pr_1\le1/2$. At success $\eta$ we obtain

```math
\eta\omega b\le(1-s)(1-r_1)S,\qquad
\eta\omega b\le(Q-s)r_1R,\qquad
\eta\omega b\le sR.
```

For positive success and small t all factors needed for division are positive. Divide the first inequality by S and the second by R, and add using $Q\ge1$. Add the third divided by R. This yields

```math
\eta\omega b(1/S+2/R)\le Q.
```

For a given arithmetic mean r of $r_2,\dots,r_m$, the products R and S are maximized at equality. Then $(1-r)^{1-m}+2r^{1-m}$ is minimized at $r=v/(1+v)$, with value $(1+v)^m$. Hence $C(t)\le Q\beta_m/(\omega b)$.

## Shared randomness for both reports

We now construct nonnegative joint masses on deterministic lists giving every quantum probability. All asymptotics below fix m. Continue to use units of $\omega/D$ for star masses. Circle masses use units of $1/D$, so each star contribution must be multiplied by $\omega$ before subtraction.

Write K for the unprimed zero set of the numbered wings. Use the uniform distribution U on all L primed sign strings. Denote the ith sign by $\sigma_i$ (twice the primed bit minus one). Write $\chi_J$ for the product of the signs in J. A row at K specifies a mass distribution over those strings. Adding $b\chi_J U$ changes only the J moment, by b. A J moment can be read together with unprimed answers off J. Its contribution therefore depends on a row only through $K\setminus J$. Transferring the same moment between two rows agreeing off J has no measurable effect. These moment comparisons suffice for every setting and sign string by the binary Fourier expansion, summing over ignored bits as required.

### Star, with Charlie unprimed

At $y=0$ put $C_0 U$ in row $\varnothing$ and zero elsewhere. At $y=1$ start with the following contributions, which add when a row is listed twice.

* Put $AU$ at $\varnothing$.
* For every $K\ni1$ put B at K, with $\sigma_1$ fair and all other primed signs positive.
* For $j\ge2$ put $BU$ at $\lbrace j\rbrace$. Add $L^2uB U$ at each $K\in\mathcal C$.

Indeed, conditioned on $y=1$ the $v_1$ contribution has the first numbered qubit in $|0\rangle$ and all others in positive primed eigenstates. All other columns contribute basis words.

Make the following changes, invisible when Charlie is unprimed. First replace $AU$ by $A\delta_-$, concentrated at all primed signs negative. In row $\lbrace 1\rbrace$ bias the fair sign to have unnormalized first moment A on the B contribution. For every J containing any $j\ge2$, pick the smallest such j and add in row $\lbrace j\rbrace$

```math
-A\left((-1)^{|J|}+\mathbf{1}_{1\in J}\right)\chi_J U .
```

For nonempty J the change in the first row is $A(-1)^{|J|}$. The second change adds A if $1\in J$. For $J=\lbrace 1\rbrace$ these already cancel. Otherwise the last change cancels their sum, using rows agreeing off J. All masses are nonnegative for sufficiently small t since $A=o(B)$.

### Circle, with Charlie unprimed

At $y=0$ start from the unfiltered rows $a^{m-|K|}U$ and subtract $\omega C_0 U$ at $\varnothing$. This leaves nonnegative rows since $C_0/B\to|\mathcal C|/L^2\lt1$.

At $y=1$ start from $a^{m-|K|+1}U$. Subtract $\omega$ times each **original** star row total times U. This accounts for the diagonal contributions. To subtract also the steering from $v_1$, for every $K\ni1$ and every nonempty $J\subseteq K\setminus\lbrace 1\rbrace$ add to that row

```math
-\omega 2^{|J|} B\,\chi_J U.
```

Indeed for any J avoiding wing one, the original positive signs of $v_1$ give moment B in every row containing one. Group these by the observed unprimed bits off J. Each group of $2^{|J|}$ rows contributes the same moment as one correction of the opposite sign in the row containing all of J. Moments involving wing one vanish for that column.

At $|K|=0,1$ there are no corrections and the row totals are respectively $(1-\omega)A$ and $(1-\omega)B$. For larger K all subtractions are $O(B)$ against an unfiltered row of at least $B/a$. Thus these rows too are nonnegative for small t.

### Charlie's primed bit

We must split each row between $y'=1$ and $y'=0$. Begin by giving $y'=1$ a fraction $1/W$ of the $y=1$ rows and $u^3/W$ of the $y=0$ rows. This reproduces the diagonal terms of Charlie's primed projector in the unprimed basis. Its cross terms are the reason for the extra columns $w_K$.

In the star, the cross term between $|J,1\rangle$ and $|\varnothing,0\rangle$ contributes only to the J moment, with every unprimed bit off J equal to one. This follows because the primed sign observable flips the computational bit, while an unprimed projector is diagonal. The coefficient from $v_1$ is $2A/W$ for every J containing one. Each $v_j$ with $j\ge2$ contributes the same at $J=\lbrace j\rbrace$. In each case use $t^3tB=A$. Column $w_J$ contributes $2Ac_J/W$. The resulting moment is $2A/W$ exactly for **odd** $|J|$, and zero otherwise.

* In the star, take away the entire $A\delta_-/W$ allocation to $y'=1$ at $(K,y)=(\varnothing,1)$, and add $A\delta_+/W$ to the allocation at $(\varnothing,0)$, where $\delta_+$ concentrates on all positive signs. The difference gives precisely the odd moments above. The latter row can supply it since $A=o(C_0)$.
* In the circle, for each odd J add $-2\omega A\chi_J U/W$ to the $y'=1$ allocation at $(K,y)=(J,0)$. This gives exactly the opposite cross terms after normalization. The baseline there is $u^3a^{m-|J|}U/W$. The correction relative to this is at most $2A/(u^3 a^{m-1})=2u$, tending to zero.

In every row the remainder goes to $y'=0$. It is nonnegative for small t and matches the complementary effect by subtraction. This completes the shared model for the entire table.

## An independent model in the limit

Set $r_2=\cdots=r_m=r=v/(1+v)$, $r_1=S/(R+S)$ and $s=S/(R+2S)$. The three limiting products $(1-s)(1-r_1)S$, $(1-s)r_1R$ and $sR$ all equal $\beta_m$. Use independent priors in list order $11,10,01,00$,

```math
P_i=(pr_i,p(1-r_i),1/2-pr_i,1/2-p+pr_i),\qquad
T=(ps,p(1-s),p(Q-s),1-p-pQ+ps).
```

For each tuple divide its product prior by its shared probability summed over the two reports, ignoring zero demands. We show the minimum ratio has lower limit at least $\beta_m$. There are finitely many tuples. Put $k=|K|$. For the numbered wings the prior on a specified tuple is asymptotic to

```math
a^{m-k}2^{-k}\prod_{i\notin K}\rho_i,\qquad
\rho_i=\begin{cases}r_i&x'_i=1,\\1-r_i&x'_i=0.\end{cases}
```

The following cases use the shared rows above, with the star weight $\omega\to1$ and $D\to1$.

* **Charlie 00.** The shared probability is at most $a^{m-k}/L$ since the two $y=0$ rows sum to the unfiltered uniform row after weighting. The prior ratio has lower limit at least $2r_1[2(1-r)]^{m-1}\ge sR$, using $r\le2/3$ and $2r_1\ge s$.
* **Charlie 01.** For $k\ge1$ the shared probability is $o(a^{m-k+1})$, since $u^3=o(a)$ and $A=o(a^{m-k+1})$. For $k=0$ the only leading contribution at scale A is the all-positive injection, of asymptotic mass A. Here the prior ratio tends to $(1-s)r_1R$.
* **Charlie 10 or 11, $k=0$.** The only leading mass at scale A is A on Charlie 10 and all negative primed signs. The limiting ratio there is $(1-s)(1-r_1)S$.
* **Charlie 10 or 11, $K=\lbrace 1\rbrace$.** At scale B there are two leading masses $B/2$ on Charlie 11, with every $\sigma_i$ for $i\ge2$ positive. The limiting ratio is $sR$.
* **All other cases with $y=1$.** Here $k\ge1$ and each shared probability is bounded by $(1+o(1))a^{m-k+1}/L$. For a singleton other than one this follows from the uniform B row up to $O(A)$ adjustments. For larger K the $O(B)$ changes are negligible. The ratio has lower limit at least $s\prod_{i\notin K}2\min(r_i,1-r_i)$. This is at least $s 2^{m-1} r_1(1-r)^{m-2}$ since $r_1\le1-r$ and at least one factor is omitted. This exceeds $sR$. Indeed $2^{m-1}r_1\gt r v^{m-2}$ by $r_1\gt1/3$, $r\lt2/3$ and $v^{m-2}\lt2$ for $m\ge3$, and directly at $m=2$.

For every fixed success probability below $\beta_m$, all the required masses therefore fit for sufficiently small t. Given the lists Bob reports each successful label with probability equal to its shared mass on the tuple times the target success rate, divided by the tuple's prior product. Give the remaining probability to failure. The prior has the observed unfiltered product law, so subtraction gives every required failure cell. This proves the matching limit for the family.

## Finite checks

Run **python3 -IBS odd_star.py**. The [exact rational replay](odd_star.py) contracts the supplied columns at each setting, checks the necessary probabilities and the shared list construction, and implements the independent response with rational priors near the limiting choice. The upper bounds use the three measured products. At $t=10^{-7}$ the strict intervals are

| Sources | Critical success at this t | Limiting success |
|---:|---:|---:|
| 3 | $(0.1715730125,0.1715731498)$ | $(0.1715728752,0.1715728753)$ |
| 4 | $(0.0866405579,0.0866406273)$ | $(0.0866403499,0.0866403500)$ |
| 5 | $(0.0435366519,0.0435366869)$ | $(0.0435364081,0.0435364082)$ |

These are probability statements under supplied preparations and measurements. The critical star events become very rare as t decreases. No finite-sample guarantee or realization on the repair law is assumed.

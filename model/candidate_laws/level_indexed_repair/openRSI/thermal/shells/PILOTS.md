# Can the two books be direct pulse reports?

**OW-27 · 2a and 2b · bounded opening 1486.** Each time 19 makes a receipt, suppose it sends its receipt number to 40. Suppose 40 does the same. At each receipt each records the latest opposite number already delivered. Can the [actual carried marks](FRONTS.md) be the readings of these two stationary pulse receivers?

For the first 93 receipts of each observer with command zero the answer depends sharply on how much the relative clock rate changes across two preparations.

| Larger rate ratio divided by smaller | Direct pulses on these prefixes |
|---|---|
| 1 | Possible |
| 1.002019044 | Possible |
| 1.002019045 or higher | Impossible |
| $15/11$, from the proposed whole-exposure clocks | Impossible |

These bounds allow arbitrarily uneven receipt gaps and each preparation its own phase and two different fixed travel times. The [round-trip test](ACKNOWLEDGEMENTS.md) quantifies the waits if delays vary.

[Native archive](fronts.json.gz) · [Exact replay](pilots.py) · [Different comparison at the extreme purchases](ROLES.md)

## What was compared

Call 19 station A and 40 station B. Use the first lap at $X=312$ or $728$, without shifted grants, on the same priority. Measure the latest opposite receipt number relative to the opposite start, clipping earlier information to zero. The two priorities give the same lists. Through receipt 93 both stations have identical reports across preparations. The [full signed causal past](../PAST_93.md) agrees as well. The native rule carries records through intermediaries. It allows waits and can skip intermediate numbers.

The **tested interpretation** adds the following assumptions.

* At a station the same local past gives the same elapsed reading across these preparations through the cut. The detector gets no separate advance report of X. Each clock is strictly increasing.
* Within each preparation one constant factor converts durations between the stationary observers. Write q for the larger factor divided by the smaller. The [square-root assignment](README.md#a-test-of-the-clocks) has counts $(132,180)$ and $(180,132)$ at A and B. It gives $q=180/132=15/11$ if the ratios apply within the trials.
* Every receipt launches one identified pulse immediately. In each preparation all pulses in one direction take the same positive time, with no missing, queued or concealed arrivals. A pulse is readable from arrival onward, including a simultaneous arrival. Observe just these prefixes. No later transmission has to occur before their comparison finishes.

A negative outcome excludes this joint interpretation. Other clock inputs, delayed relays or a separate light instrument remain possible. The [factor 9/4](OPTICS.md#a-wider-separation) refers to **different trials**. This result tests a premise for interpreting the whole family.

## Two paths from B's first to last receipt

Write $b_j$ for the date of B's j-th receipt, $b_1=0$. Absorb the smaller conversion into A's units. In B's units the two sets of A dates are $m a_i$ plus a phase, with $m=1,q$. Absorb each phase into effective delays $p_m$ from B to A and $r_m$ from A to B. Either can then have either sign but $p_m+r_m\gt 0$.

If A at i knows at least j then $m a_i\ge b_j+p_m$. Otherwise $m a_i\lt b_j+p_m$. For B at k hearing at least i the corresponding condition is $b_k\ge m a_i+r_m$. The strict reverse applies if the mark is smaller. These comparisons include the first not-yet-heard number even when later marks skip it.

Read each row below in alternating order, B then A then B and so on. Both start at B[1] and end at B[93]. The replay checks **each leg** from the appropriate local report.

| Path | B indices in order | Intervening A indices | Status of preceding index on every leg |
|---|---|---|---|
| P | $1,4,7,\ldots,91,93$ | $2,5,8,\ldots,92$ | Heard at least that number |
| Q | $1,2,5,8,\ldots,92,93$ | $1,3,6,\ldots,93$ | Still below that number |

Path Q lists comparisons. No causal transmission along an unheard leg is inferred.

Combine one forward and one return inequality, choosing one preparation on one leg and the other on the next. The middle date cancels because both histories have the same local dates. With $\alpha=p_q+q r_1$ and $\beta=q p_1+r_q$ define

```math
F(b)=(b+\alpha)/q,\qquad G(b)=qb+\beta .
```

For example, using $m=q$ outward from B and $m=1$ on the return gives the lower bound F on the next B date on P. On Q it gives a strict upper bound F. The reverse choice gives G. Both functions increase. Use the 31 pairs on P in two ways and the 32 pairs on Q in the opposite order. Writing powers for iteration gives

```math
\max\lbrace G^{16}F^{15}(0),G^{15}F^{16}(0)\rbrace \ \le b_{93}< F^{16}G^{16}(0).
```

Put $S_j=1+q+\cdots+q^{j-1}$ and $C=\alpha+\beta$. The upper bound is $C S_{16}/q^{16}$, so $C\gt 0$. The lower bounds are $q S_{15}\alpha+S_{16}\beta$ and $S_{16}\alpha/q+S_{15}\beta$. Their weighted average with weights $1/(q+1)$ and $q/(q+1)$ is $C(S_{16}-q^{16}/(q+1))$. Hence

```math
\boxed{u=(q+1)S_{16}>q^{16}\big(q^{15}+(q+1)S_{15}\big)=v.}
```

Dividing by $q^{16}$ leaves a strictly decreasing left side and a strictly increasing right side. At 1 their original values are 32 and 31. Rational substitution proves the displayed bracket for their single crossing. Equality fails because the upper path is strict.

## Eight receipts each already exclude the proposed contrast

Here is a short test requiring no polynomial arithmetic. For $q=15/11$ only these readings are needed.

| Station | Latest opposite receipt at local receipts 1 to 8 |
|---|---|
| A | 0, 1, 1, 1, 4, 4, 4, 7 |
| B | 0, 0, 2, 2, 2, 2, 5, 5 |

Use the notation above and rescale times so $C=1$. Write $c=\alpha/q$, $e=\beta=1-qc$, $y=p_q+r_q$. A heard pair gives not only the bounds F and G but also $b\mapsto b+y$ by taking both legs at q.

* The heard comparisons B[1], A[2], B[3], A[5], B[7] give $b_3\ge\max(c,y)$ and $b_7\ge\max(qb_3+e,b_3+y)$.
* A[8] knows B[7] but lacks B[8]. At rate 1 use $a_8\ge b_7+p_1$ and at q use $q a_8\lt b_8+p_q$. Thus $b_8\gt qb_7+e-y$.
* On the list B[1], A[1], B[2], A[3], B[5], A[7], B[8] every comparison is still short of its preceding number. Thus $b_8\lt F(G^2(0))=1+1/q-qc$.

Combining gives

```math
\max\lbrace q+1-qc-y,\ (q^2-1)y+(q+1)e,\ 1+(q-1)y\rbrace <1+1/q-qc .
```

The first term requires $y\gt q-1/q=104/165$. The others give

```math
(q^2-1)y+q-1/q<q^2c<1-q(q-1)y,
```

so $y\lt 671/2460$, a contradiction.

**Seven each still fit.** Take $a=(0,25,89,90,152,177,178)$, $b=(0,90,149,150,210,211,299)$ and $(p_1,r_1)=(1,123)$, $(p_q,r_q)=(34,91)$. The replay checks every pulse comparison. Thus eight is the smallest common receipt budget for this test, using just these reports.

## Why the entire prefix fits below the threshold

Use one travel time $d=(u+v)/2$ in B's units for both directions in both trials. Choose origins afresh. Put $a_{47}=b_{47}=0$.

* Starting with $b_{46}=-u$, work backwards along P. For $i=14,\ldots,0$ set $a_{2+3i}=b_{4+3i}-u$, then $b_{1+3i}=q a_{2+3i}-u$.
* Work backwards along Q. For $i=15,\ldots,0$ set $a_{\max(1,3i)}=(b_{3i+2}-v)/q$, then $b_{\max(1,3i-1)}=a_{\max(1,3i)}-v$. Both rules give $b_1=-u(q^{15}+(q+1)S_{15})$.
* Set $a_{3i+1}=a_{3i}$ for $1\le i\le15$ and reflect by $a_{94-i}=-a_i$ for $1\le i\le46$. Reflect the two B paths separately by $b_{94-3i}=-b_{1+3i}$ and $b_{95-3i}=-b_{3i-1}$ for $1\le i\le15$, with $b_{93}=-b_1$. Set $b_{3i}=b_{3i+(-1)^{i+1}}$ for $1\le i\le30$.

For each $m=1,q$ the provisional dates $ma_i,b_j$ are nondecreasing. For each of the 186 readings, the time from the pulse whose number is recorded, if positive, is at least u. From the next pulse the signed time is at most v. This last comparison is also checked when the reading is zero.

For strictly increasing dates add $i(u-v)/(8\cdot93q)$ to each local date of index i **before** conversion. Each date moves by at most $(u-v)/8$. All the pulse tests stay on the indicated sides of d. Common local dates are preserved. One may translate origins and put later pulses beyond the observation window. This proves existence on the specified prefixes. Extending these dates to the whole funding menu with prescribed exposure durations would be an additional requirement.

**How to audit the 1,106 polynomial signs.** Every gap just tested is a polynomial in $x=q-1$ of degree at most 32. On P at most 15 multiplications by q follow u. On Q the 16 divisions cancel against the factor $q^{16}$ in v. Conversion adds at most one degree. The replay evaluates at integer $q=1,\ldots,33$ and uses the forward differences at $x=0$ as coefficients of $\binom{x}{j}$. It expands in powers of x, scaling by $32!$, and checks that the constant plus all negative terms evaluated at $101/50000$ is nonnegative. That is a lower bound throughout the interval, which includes the threshold. The replay also checks every actual arrival list at 1 and 1.002019044. The initial search used a numerical linear program. Neither the bound nor the construction uses a numerical optimizer in the proof.

Run **python3 -IBS pilots.py** here.

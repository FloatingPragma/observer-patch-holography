# When does a home hear its opening sign again?

**Janus Scatter · 2a · Observer measurements.** On the 80-home screen,
home 0 compares the second sign it sent on contact 0 at opening with the
signs it receives later. With independent fair openings the expected
product first differs from zero at receipt 5 on contact 2. At receipt 6
on contact 1 the prediction is $7/128$. Choosing the turn by an independent
fair coin would give $1/32$ there.

These are exact predictions of the [planned sign rule](PLAN.md).
The [calculation](returns.py) uses the contact order and the law on
signs. It contains no sample readings. The final law remains open.

## What to compare

Number each home's contacts $0,1,2$ cyclically. Write $X_{h,k}(0)$
for home $h$'s opening $y$ on contact $k$. At receipt $r$ the home
reads the neighbour's word from entry $r-1$. Use the sign addressed
to this home, ignoring forwarded openings. On a later word the sign
sent on contact $k$ is $b_i a_{i+1} a_{i+2}$ with $i=k+\delta$
modulo three, where $\delta$ is the recorded comparison route and
$a_i,b_i$ are the second signs on the two pages of pair $i$.

Let $u_{h,j}(r)$ be this arriving sign. The prediction is for
$\mathbb E[X_{h,i}(0)u_{h,j}(r)]$. Both signs have mean zero. The
first receipt compares two different authors' openings. Receipt 6
on 20 homes reads the last authored word at entry 5. The receiving
home writes no further reply there.

## A finite proof for all ordered pairs

At a home with incoming triple $u$, let $d$ be its majority sign. The
outgoing sign $v_k=u_{k-d}$ also equals $u_{k-u_k}$. If $u_k$ differs
from the majority, its two neighbours agree. Thus

$$
v_k=\tfrac12\big(u_{k-1}+u_{k+1}+u_k u_{k-1}-u_k u_{k+1}\big).
$$

The rotation preserves the majority. Its inverse is $u_k=v_{k+v_k}$,
which exchanges left and right in the formula. Exchanging the two ends
of each contact is a permutation too. The full sign array therefore
remains uniform at every active entry, including independence of the
signs **within** that entry.

Expand each reading as a sum of products of signs at one common entry.
These products are the Walsh basis. A product is specified by the set
of contacts it contains, with direction retained. Multiplication cancels
repeated factors because their square is one. Two products have expected
product zero unless their sets agree, in which case it is one.

1. Choose entry $\min(2,r-1)$. Express the opening sign there using the
   inverse, across the contact at each step.
2. Express the arriving sign at the same entry by substituting the forward
   formula into the word of its sender. This takes at most three steps.
3. Multiply the coefficients of matching sets and sum. The [finite check](test_returns.py)
   covers every home and all nine ordered pairs at each receipt. It uses
   integer coefficients with a common power of two as divisor.

For home 0's return from slot 0 to slot 1 at receipt 6 the matching sets
contain one, two, three or four signs. Their contributions by size are
$1/32$, $2/128$, $1/256$ and $1/256$. Their sum gives $7/128$.

| Homes | Receipt | Nonzero pairs | Expected product | Independent fair turns |
| --- | --- | --- | --- | --- |
| 20 | 5 | 120 of 180 | $1/16$ | $1/16$ |
| 80 | 5 | 120 of 720 | $1/16$ | $1/16$ |
| 80 | 6 | 360 of 720 | $7/128$ | $1/32$ |

Every other entry through receipt 6 is zero in both columns. This
includes all four earlier receipts. For each nonzero pair, consistently
turning one step in the same sense traces a five- or six-contact circuit
from the sending slot back to the receiving slot. A fixed positive turn
returns the sign with certainty on half these pairs. A fixed negative
turn selects the other half. For independent fair turns at each home
and entry, the product mean is the probability of that return. The
check counts all $2^{r-1}$ choices along the path. With independent
second signs on all pages, the decoded triple at each active entry
is fresh and uniform given the preceding words, so all these opening
correlations vanish.

**2b · Shared records.** The comparison needs agreement on the sending
contact and its receipt. A correlation measures a statistical return
in local entries. It supplies neither elapsed time nor physical range.

Run the finite checks from the repository root.

~~~sh
python -m pytest -q model/candidate_laws/janus_scatter/test_returns.py
~~~

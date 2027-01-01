# Three readings from 18 predict three between its neighbours

**2a and 2b · Same [two-source survey](PLAN.md).** Give each
buyer 2,880 grants on a fresh copy. Observer 18 and its three
neighbours obtain the same three squared work ranges from 18
on both source allocations and the routed replacement. Those
three readings predict every squared work range **between**
the neighbours within one count in 8,640. This is a retrospective
check of the [work implication](PATCH.md) on the initial budgets.

## What each comparison needs

Let $q$ be the grant budget. To compare two homes, add their issue
counts when each buys for itself. Subtract the issues each makes
when the other buys. The common blank cancels. Dividing by $3q$
gives the squared work range. The [reader](radial.py) first uses
only pairs containing 18. It leaves out the issues of each
neighbour on a different neighbour's grant.

Write $r_i$ for the squared ranges from 18 to $i=7,35,9$.
In the limiting work matrix the three rows sum to one because
those neighbours exhaust 18's three contacts. A symmetric
three-by-three matrix $C$ with diagonal $r_i$ and those row sums
has a unique off-diagonal part. For distinct $i,j,k$ this gives

$$
 C_{ij}=(1-r_i-r_j+r_k)/2,\qquad
 \widehat D_{ij}=r_i+r_j-2C_{ij}=2r_i+2r_j-1-r_k .
$$

Apply this rule to the finite radial readings. The table gives
**observed minus predicted** squared work ranges in units of
$1/(3q)$. The three pairs are (7,35), (7,9), (35,9) in order.

| Budget | Funding 3,3,0 and routed replacement | Funding 4,1,1 |
|---:|---|---|
| 40 | 7, −6, −2 | 7, −6, −2 |
| 720 | −2, 6, 2 | 2, 5, 4 |
| 2,880 | −1, 0, 1 | 0, 1, 1 |

## Can the same local description work on both preparations?

At 40 the squared range to 7 falls below the lower bound on
every limiting response of the verified contacts. At 720 each
predicted matrix lies within the two form bounds but the matrices
differ. At 2,880 the radial readings give one common matrix

$$
 C=\frac{1}{17280}
 \begin{pmatrix}
 11908&2920&2452\\
 2920&11438&2922\\
 2452&2922&11906
 \end{pmatrix}.
$$

It lies between the two limiting form bounds. Every entry of
the measured symmetric matrix differs from $C$ by at most
$1/17280$ on all three arms. The [cosine bounds](PATCH.md)
therefore apply to these finite readings as well. This uses
only the inequalities on $C$. Whether an actual completion
has precisely that limiting matrix is a separate question.
The comparison calibrates a local work instrument. Interpreting
its readings as proper ranges and optical angles still requires
an independent physical test.

Run **python3 -IBS radial.py** to replay the [four local
books](sky.json.gz) on every initial purchase.

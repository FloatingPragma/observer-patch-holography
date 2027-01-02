# The state budget after a prefix

**PC-005056, observer 19.** Sixty further word and memory pairs satisfy the strict comparison
$$
 P_d(w)<P_d(0^{D-1}1),\qquad D=D(w).
$$
All sixty have $D>2d$, where the [single-tick peak theorem](README.md) gives an upper bound below $1/4$ and leaves the exact benchmark open in general. We compare with an **attainable lower bound** on that benchmark.

Use the [same 100-bit records](RECORDS.md), preparation, local clock and autonomous predictor. The positions of the five ones are $(i,i+1,i+19,c,e)$ counting from one. The new dimensions are as follows.

| i | c | e | Additional strict dimensions |
|---:|---:|---:|---|
| 20 | 43 | 47 | 19–20 |
| 20 | 45 | 51 | 19–20 |
| 20 | 47 | 55 | 19–20 |
| 24 | 53 | 63 | 20–24 |
| 24 | 55 | 67 | 20–24 |
| 26 | 49 | 61 | 19–20, 23–26 |
| 26 | 55 | 62 | 19–20, 23–25 |
| 34 | 57 | 61 | 19–20 |
| 34 | 59 | 65 | 19–21 |
| 34 | 61 | 69 | 20–22, 26 |
| 38 | 67 | 77 | 19, 22–25 |
| 38 | 69 | 81 | 19–20, 24–26, 29–30 |
| 42 | 65 | 77 | 19, 21–25 |
| 42 | 71 | 78 | 19, 21–25 |

## A test for any split

Write $w=uv$. Let g be the [clock construction's lower bound](RECORDS.md) at D, and U any upper bound for $P_d(u)$. If a device achieves probability at least g, the best probability of v over starting states in this device must be at least $p=g/U$. This follows by conditioning on success on u, with no independence assumption. The first $N=D-|u|$ suffixes of v still clash pairwise. Take a split with $|u|<D$ and $U>0$. For $p>1$ the comparison is already strict. At $p=1$ the suffix requires certainty, impossible when $d<N$ by the suffix criterion. For $0<p<1$ we may use either cut argument on these N offsets, even when the full word lies outside the exact single-tick band.

For $p>1/4$ consider each possible first offset t below N at which the maximum suffix probability $M_t$ exceeds half, or $t=N$ if absent. For a wait $v[a:b]$ consisting of one repeated bit followed by its opposite, let k be d minus the count of distinct states set aside by [the half cut](CUTS.md#cuts-at-one-half). If $k\le0$ this cut is impossible. For $0<k<b-a$ the [first-stop argument](CUTS.md#conditioning-on-the-first-stop) gives
$$
 p\le M_a\le C(k,b-a)M_b,\qquad
 C(k,n)=c_{\max(1,\lfloor k/(n-k)\rfloor)} .
$$
Since $C<1/2$, each of $a\ge t$, $b<t$ or $C<p$ rules out the cut.

For $p>1/3$ we can also use [the second cut](HIGH.md), where t is the first offset with $M_t>1-p$. The same proof applies with p a lower bound, since $p/(1-p)>1/2$ and every late owner has probability strictly greater than $1-p$. Apply its state count and test the waits with $a<t$. A bound with $b<t$ gives $M_a<(1-p)/2<p$. The test $C<p$ still works for all the waits.

Excluding every cut of either type suffices. Compactness gives strict inequality for the optimum.

## Splits on these records

* For $d<i$ take the first i bits. Their terminal 1 gives $U=C(d,i)$.
* For $d=i$ also take the next 1 and the following 0. The prefix $0^{i-1}110$ has complexity $i+1$, so the [sharper three-run bound](WAITS.md) gives $U=c_{d-1}$. The zero matters. Stopping just after the adjacent ones would permit a deterministic i-state chain with a permanent final 1.

Run `python3 -IBS remainder.py`. The [checker](remainder.py) skips the previously proved pairs. The half cut suffices for 57 additions and the second cut gives three further additions. Six of the sixty use the longer prefix. As controls the checker applies the same cuts to single ticks of both bit conventions through length 16, which cannot fall strictly below their own attainable benchmark.

# A neighbour difference on one local clock

**2a · OW-03/30 · Retrospective.** At intake 34 worker 65255 reads **49, 50 or 51** credits. The value gives the signed difference between two other observers' first responses. Worker 65165 does the same for the next pair. Neither needs to collect the other notebooks.

[Three-reader preparation](../README.md) · [Free books](../../../independent_time/books.json.gz) · [Exact checker](read.py)

Use the eight first/opposite launches on each bounded Level 202 scan. Let $L,M,R$ be the signs at the first primary marks of 65266, 65180 and 64128. First gives −1, opposite +1. After the early offers, count each uninterrupted group of incoming payments as one intake. At its end read the cumulative number of individual receipts since release. The following forecasts hold on both scans, including both choices of the third launch.

$$
N_{65255}(34)=50+(M-L)/2,\qquad N_{65165}(42)=62+(R-M)/2.
$$

| Neighbour pair | ff | fo | of | oo |
|---|---:|---:|---:|---:|
| Left then centre, 65255 at 34 | 50 | 51 | 49 | 50 |
| Centre then right, 65165 at 42 | 62 | 63 | 61 | 62 |

For example, ofo gives 49 and 63. Reversing just the centre to o gives 50 and 62. Reversing all three instead gives 51 and 61. This is a signed reading. No common zero or duration per credit enters.

The checker searches all 52 books separately on each scan. At every fixed intake reached in all eight trials, partition the eight counts by whether the two selected signs agree. Even an arbitrary decoder needs disjoint sets of counts. The table contains the **only** two site and intake choices that work. No single count says whether the left and right signs agree. In particular, moving the appointment by one intake loses the distinction. A whole page or a different stopping rule is another test.

## A lag measurement with no chosen origin

Let $n_j$ count the incoming payments in intake $j$ at either worker and $r$ be its table appointment. In these trials the same signed difference equals $n_r-n_{r-7}$. The checker compares the entire ordered incoming groups including payloads. Intakes through $r-7$ depend only on the first member of the pair. Only $r$ and $r+1$ depend on the second. The rest agree. Thus any sum of functions of windows spanning **fewer than seven intake gaps**, without earlier counters or memory, separates into two one-launch terms.

Over the complete book of $m$ intakes compute $V(k)=\sum_{j=1}^{m-k}(n_{j+k}-n_j)^2$. Keep the ends open. The mixed difference $V_{ff}+V_{oo}-V_{fo}-V_{of}$ is zero for lags 1 through 6, then **−2, +4, 0** at 7, 8 and 9. At seven the only term spanning both changes starts at $r-7$. Its square counts one disagreement. This survives the [additive price cancellation](../WORK.md).

| $V(7)$ | ff | fo | of | oo |
|---|---:|---:|---:|---:|
| 65255, scan 0 | 78 | 76 | 81 | 77 |
| 65165, scan 0 | 126 | 124 | 129 | 125 |
| 65255, scan 1 | 112 | 110 | 115 | 111 |
| 65165, scan 1 | 116 | 114 | 119 | 115 |

Using 65255 on scan 0, subtract its ff value. Keeping the changes $0,-2,+3,-1$ predicts the other three rows from their ff values. An additive forecast instead gives **+1** for oo. This is a split of archived trials with repeated local inputs. Also, $V(8)/(m-8)<V(7)/(m-7)$ on every row and setting. Interpreting these exact means as stationary squared differences under one positive self-adjoint contraction would require nondecreasing values, since each mode contributes a nonnegative weight times $1-\lambda^k$ with $0\le\lambda\le1$. Finite samples from a stochastic process need not equal its expectations.

## Limits and controls

* Subtract the two clock references to give $a,b$. Then $a^2+b^2$ is zero on either uniform launch and two on either alternating launch. It is a measured disagreement count. The weighted sum as an interaction energy would require an independent price. The records still admit separate oscillators with delayed local influences.
* The two counts identify six of eight sign triples. The two uniform triples tie and have opposite [predicted quarter signs](../QUARTER.md). Given $M$ as well, the fitted quarter sign is $M(-1)^{a^2+b^2}$. Computing it from these late readings supplies no independent intervening measurement.
* For the other 56 settings per scan a natural extension uses the first primary companion bit of the first reader and the first secondary bit of the second. They coincide within one reader on f and o. Predict the second bit minus the first as the clock offset. This passes **36/56** and **30/56** respectively on each scan. On Level 5 neither corresponding worker, 1623 or 1995, has a single intake giving the signed difference plus a common constant even on f/o, in either scan.

Run `python3 -IBS read.py` here. The checker verifies the archived payments, their endpoints on enrolled links and both original settings of each launch.

# Equal return counts can require different minimum work

**Homes 2 and 12 both have a six-tick earliest neutral return
via 6. The minimum separating work is two units to 2 and four
to 12.** The signed record retains the opening address 0. The
return probes the distance to 6. These distances need not agree
up to a fixed offset.

[Native check](offset.py) · [Earliest returns](FRONT.md) ·
[Earlier routes to 12](../FIELD.md) · Duet L0 · 1 and 2a

[Recovering the excess with a returning probe](../face_signal/AVAILABLE.md)
tests whether an observer can actually collect the difference between
the cost of a stable path and its minimum.

## Hold out a new direction

Keep the opposite sign at 6 and follow the sign that starts at 0.
Measure work by the two reserve debits at each shared crossing.
After the last crossing follow the one spare half until it visits
6 and returns, counting each successive holder's ready marks as
in [the return test](FRONT.md). A prior displacement or cancellation
of the sign is a miss. Write $N_*$ for the first count with positive
success probability. The readings $(2,0)$ and $(4,1)$ at 0 and 1
fix the linear prediction $W=N_*/2-1$.

| Signed route | Shortest outbound payments | $N_*$ | Predicted work | Minimum | Chance at $N_*$ after launch |
|---|---|---:|---:|---:|---:|
| 0–1–2 | 2–1–0–6 | 6 | 2 | 2 | $2.18553\,10^{-12}$ |
| 0–4–7–17–12 | 12–11–16–6 | 6 | 2 | 4 | $1.87592\,10^{-12}$ |
| 0–1–2–9–18 | 18–9–2–1–0–6 | 10 | 4 | 4 | $1.02856\,10^{-18}$ |

Each payment path can be retraced immediately. The code then
reverses the signed route, recovers every reserve and clears the
seams before checking strict cancellation at 0–6. This continuation
establishes support. The probabilities in the table include every
earliest success without conditioning on the refund. The full
probabilities can distinguish 2 from 12 even though $N_*$ cannot.

## Why a cheaper path to 12 cannot fix the comparison

Let $s$ be the moving sign and $D$ the signed incidence matrix.
With blank opening edges, at any endpoint $c$ before cancellation
with the other sign still at 6, $De=s(\delta_c-\delta_0)$.
Use the potential $h(x)=s\,d(0,x)$ on the contact graph. Adjacent
values differ by at most one, so the integer edge readings give

$$
 d(0,c)=h^\top De\le\sum_i|e_i|\le\sum_i e_i^2=W.
$$

The last equality counts net work, including any face refunds,
since the two load costs have not changed. All three routes attain
the bound. Thus the minima above hold even if the budget is relaxed.
At a given separation $d(c,6)$ the triangle inequality still gives
$W\ge d(c,6)-1$. The original routes attain that minimum over
the choice of endpoint at each separation. At 12 this bound is
strict. Both sign assignments give the same results.

## What the supply fixes

Use single loads elsewhere and upper ray 4 everywhere. For a route
of $k$ edges give 0 all $2k+1$ spare halves, leaving everyone else
at the six-half floor. Match approved reserve transfers down the
route, $k+1$ on the first edge, $k$ on the next, down to two
on the last. Return one half along the entire route. Consecutive
questions share an actor. The reserves now match the [funded
launch](../SEPARATION_WORK.md). Require the moving settings with
work 3 and phase 4 on the singles left behind. Unrelated questions
that miss every home with a pending requirement are summed out.

**12 and 18 start from the identical opening** with nine spare
halves. Once only one half remains, conservation already fixes
net work at four. Their different return counts violate the
calibrated slope on this common opening. The comparison of 2 with
12 uses different budgets because retaining just one spare after
the two different minima requires it.

These are finite calculations. Including the initial transfers,
launch and earliest return gives probabilities per opening of
$1.24\,10^{-31}$, $3.87\,10^{-64}$ and $2.08\,10^{-70}$ in table
order. No sample precision is claimed. The comparison excludes
endpoint-independent work from this return count on the specified
openings. Colour identification, physical length and the OW-22
tension remain open.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.offset
~~~

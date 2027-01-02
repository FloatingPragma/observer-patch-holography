# How far can a reading drift between two payments?

**Level-indexed repair v0.1 · 1, 2a and 2b · Complete Level 0.** The final law remains open. Use the notation of the [local response calculation](PROOF.md). This comparison concerns the separate grants in the [first plan](PLAN.md). Keep a single extra unit in circulation until collection and start each trip at $s=6$.

## Exact return after a fixed purchase

Start after settling the opening with four units per worker. Every worker has issued at least once. Its last issue points either to collection or to a worker whose last issue occurred later, since that worker must still dispose of the extra unit. Hence the last doors have no cycle.

For a purchase of 6,480 units at $s$ the proposed numbers of turns $\tau_i=6480 J_{is}$ are integers. Equivalently, on the full contact map check $L\tau=6480 e_s$ with the turns from [the single-source calculation](period.py). Put the whole purchase on the ledger even when it is paid out one unit at a time. No worker can be the first to exceed $3\tau_i$ issues. At that point it has used all its proposed issues and received at most its proposed receipts, leaving no extra unit to pay.

At settlement the unused script balances at every worker because both scripts end with one resident each. Any worker with an unused issue has its last proposed issue unused. That door is its old last door since the proposed turns are whole. No unused issue goes to collection by summing the balances. Its recipient must also have an unused issue. Following last doors would give a cycle. Therefore the script completes, the hands return and a second identical purchase under the same grant rule repeats the local operations. The rule for choosing doors ignores payloads.

## Between arbitrary source marks

Cut immediately before two payments from $s$ to the same receiver $c$, separated by $n$ such marks. Each cut places the live unit at $s$ and every passive worker has one resident. The sender makes $n$ whole turns. The interval includes the first receipt and excludes the second. Use each receiver's own marks, which can occur at different points in the source turn.

Write $d_i$ for a third of the actual issues and $\epsilon_{ij}$ for the number sent through a door minus $d_i$. At each worker the three errors sum to zero. The squared sum is at most $2/3$ by the three possible remainders. There is no error at $s$. For the passive workers put

$$
w_i=J_{is}/J_{ss},\quad
B_{ij}=J_{ij}-J_{is}J_{sj}/J_{ss},\quad
b_i=\sum_{v\sim i}\epsilon_{vi}.
$$

Use $w_s=1$ and zero potential at collection. Extend $B$ by zero on $s$ and collection. Multiplication by $L$ shows that $w$ is harmonic off $s$ and $B$ inverts the passive block. Counting incoming units gives $d=nw+Bb$ there.

**Credits.** The gap at $c$ is $3d_c$. In the residual divided by three, the coefficient of $\epsilon_{vi}$ is $B_{ci}$. First subtract $B_{cv}$ at each passive sender. The squared sum of the differences is at most $2B_{cc}$ by the edge energy identity, counting the two orientations and omitting grounded senders. Their sum at sender $v$ is $-\delta_{cv}$. Removing the per-sender mean preserves the residual and subtracts another $1/3$ from the squared bound. Cauchy–Schwarz gives, with $N=38$,

$$
(\Delta H_c-3nw_c)^2\le6(N-1)(2B_{cc}-1/3).
$$

The diameter of the list $H_c(k)-3kw_c$ tests all pairs of endpoints. To predict an interval elsewhere, retain all integer $n$ consistent with the first reading and take the outer endpoints of the resulting bands at the second receiver.

**Joint currents.** Orient each contact once and write $D$ for incidence with positive sign at the tail and negative at the head, keeping only passive rows. Include collection edges. Write $\eta_{ij}=\epsilon_{ij}-\epsilon_{ji}$, with no error from collection. Its squared norm is at most $4(N-1)/3$. Net currents minus the differences of $nw$ have the form $\eta+D^T(d-nw)$ and zero passive divergence. Since $DD^T=B_{UU}^{-1}$ on passive rows $U$, this residual is the orthogonal projection $(I-D^TB_{UU}D)\eta$.

Orient the three contacts away from $c$. On the first two, the principal block of the projection is

$$
K_{ij}=\delta_{ij}-B_{cc}+B_{ci}+B_{cj}-B_{ij}.
$$

For the two measured residuals $z$ the minimum squared norm of an input giving them is $z^T K^{-1}z$, by projection onto the span of those two rows. The reader checks positive definiteness on all three stars. This value cannot exceed $4(N-1)/3$. The third residual follows by conservation. The largest quadratic distance among residual prefixes occurs at a pair of vertices of their convex hull by convexity in each argument. The [reader](clock.py) checks those pairs exactly and the test compares against direct enumeration on a prefix.

With a bulk release, other units can be in flight at a cut. Total turns still return at the end of the purchase. The interval proof requires the single live unit.

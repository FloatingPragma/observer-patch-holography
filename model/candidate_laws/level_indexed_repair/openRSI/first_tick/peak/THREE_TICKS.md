# Three equally spaced ticks and one sharp state bound

**PC-005056.** Use the [autonomous classical predictor](README.md). A single preferred state for a block gives an exact ceiling of $7/27$ on three repetitions followed by a conflicting answer. Counting preferred states for different positions of a tick gives a bound for a family that includes binary words with six runs. It proves the single-tick comparison on the band specified below, and gives a separate proof of 35 of the [additional strict comparisons](REMAINDER.md) for observer 19.

## One state above half

Let U and T be incompatible finite output strings. Suppose at most one state has probability greater than half of emitting U. From any start,
$$
 P(UUUT)\le7/27 .
$$

If there is no such state, three consecutive copies already cost at most $1/8$. Otherwise call the unique state H, and all other states low. Write $Q_{ij}$ for the probability of emitting U and moving from i to j, $u_i=\sum_j Q_{ij}$ and $t_i=P_i(T)\le1-u_i$. Put

$$
 x=Q_{HH},\qquad y=\sum_{i\text{ low}}Q_{Hi}u_i\le(1-x)/2,\qquad
 h_j=P_H(U^j T).
$$

We have
$$
 h_1\le x(1-u_H)+(u_H-x)-y\le1-x-y,\qquad
 h_2\le xh_1+y\le(1-x^2)/2.
$$
A low start also gives $UUT$ probability at most half. Thus a low start gives $UUUT$ probability at most a quarter.

For H, expand at the first move to a low state in the first two copies. The same continuation appears with two different lengths left, so keep their probabilities together:
$$
 h_3=x^2 h_1+\sum_{i\text{ low}}Q_{Hi}\sum_j Q_{ij}
       \bigl(xt_j+P_j(UT)\bigr).
$$
At H the bracket is at most $x+h_1\le1-y$. At a low j it is at most $x(1-u_j)+u_j\le(1+x)/2\le1-y$. Hence
$$
 h_3\le x^2(1-x-y)+y(1-y)
      \le \frac{1+x^2-2x^3}{4}\le\frac7{27}.
$$
The first expression is nondecreasing up to $y=(1-x)/2$, since $1-2y-x^2\ge x-x^2$. The final maximum is at $x=1/3$.

For equality take $U=0,T=1$. H always emits 0, returning to H with probability $1/3$ and otherwise advancing. The next two states each emit 0 and advance with probability half, or emit 1 and stop counting. A final state always emits 1. Use the final state after either early 1 as well. From H the probability of 0001 is $7/27$.

## Three ticks in a longer record

Take
$$
 w=0^{m-1}1(0^{q-1}1)^2 0^s,\qquad m,s\ge q\ge1,\qquad
 \delta=\mathbf 1_{s\ge m},\qquad N=m+2q+\delta .
$$
This N is the deterministic complexity. The final $10^s$ is unique since the gaps have only $q-1$ zeros. The entire final run occurs earlier exactly for $s<m$, and otherwise the longest repeated terminal string has $s-1$ zeros.

For $d<m+q$ put $C(k)=0$ for $k\le0$ and otherwise, for $k<m$, use the [peak bound](README.md)
$$
 C(k)=c_{\max(1,\lfloor k/(m-k)\rfloor)},\qquad c_j=(j/(j+1))^{j+1}.
$$
Then
$$
 \boxed{\displaystyle
 P_d(w)\le\max\left\{\frac7{27},\,
      \frac{C(d-q-\delta)}{1+C(d-q-\delta)},\,
      C(d-2q-\delta)\right\}.}
$$

Fix a device with maximum probability p of w over starting states, and let h be its maximum probability for the suffix after the first tick. Assume $p>7/27$.

**First show $h\ge2p$.** For each $0\le r<q$ put $U_r=0^r10^{q-1-r}$. The word contains $U_r^3 0^{r+1}$ starting r zeros before its first tick, since $m,s\ge q$. Its probability from some start is at least p. The terminal $0^{r+1}$ conflicts with $U_r$. The first result therefore requires at least two states giving $U_r$ probability greater than half. These pairs are disjoint because the different blocks clash.

If $h<2p$, the same device must have $m-q$ further states. Indeed for $q\le r<m$ the suffix starting r zeros before the first tick has maximum at least p. Its owner gives $0^r1$ probability at least $p/h>1/2$. These prefixes clash with one another and every $U_j$. This would force $d\ge m+q$. Hence **$h\ge2p>1/2$**.

**Reserve the final wait.** Use zero-based offsets for the remaining suffixes. Choose one maximizing state for each suffix starting at $m+q,\ldots,N-1$. These $q+\delta$ states are distinct since each maximum a is at least h and the suffixes clash. At such a state any earlier suffix starting at $0\le j<m$ has probability at most $(1-a)a\le1/4$. Indeed, through use $m+q$ of the original record it already contains two ticks, whereas the chosen suffix has at most one tick in total. If it starts at the final run alone, $s\ge m$ guarantees conflict by the first tick. If the first tick positions match, the chosen suffix has at least q zeros after its tick. Thus the clash always occurs by use $m+q$, and the continuation from there has maximum at most a.

Apply [the first-stop argument](CUTS.md#conditioning-on-the-first-stop) for the first tick at m. A reserved state gives every tested continuation probability below p. This gives
$$
 p\le C(d-q-\delta)h .
$$
If $h\le1-p$ this yields the middle term. Otherwise reserve **all** $2q+\delta$ suffix owners from m through $N-1$. Each has probability greater than $1-p$ of its suffix. These owners are distinct, and at each the earlier continuations cost less than p. Repeating the argument gives the last term. In either step a nonpositive count of remaining states already precludes a maximizing start.

## Comparing with the single tick

For $2N/3\le d<m+q$ put $R=\lfloor d/(N-d)\rfloor\ge2$. The first two terms are strictly below $c_2=8/27$, since $C(k)<1/e$. In the last term $m-(d-2q-\delta)=N-d$, so it is at most $c_R$. This proves
$$
 P_d(w)\le P_d(0^{N-1}1)
$$
on that band, strictly if $\lfloor(d-2q-\delta)/(N-d)\rfloor<R$.

For an example attaining the benchmark take $m=18,q=2,s=18,d=17$. Then $N=23$, $R=2$ and the first tick uses a 12-state clock. In general for $s\ge m$ and $k=d-2q-1\ge R(N-d)$, use the [clock on k states](README.md#attaining-the-value) for the first tick at m. Follow it by $2q$ deterministic outputs for the two remaining intervals and a single state emitting permanent zero. This attains $c_R$.

Run `python3 -IBS three_ticks.py` in this folder. The [check](three_ticks.py) verifies the sharp example, tests the prefix and suffix counts and applies the displayed bound to the three equally spaced final ticks in observer 19’s [full receipt records](RECORDS.md). It takes the first i bits for $d<i$ or the first $i+2$ for $d=i$, with the bounds in [the prefix calculation](REMAINDER.md). Discard the adjacent 1 if it was left over. Apply the three-tick bound with $m=18$ or $17$ respectively and the actual final run of zeros. The resulting strict comparisons are included in the 60 already counted there.

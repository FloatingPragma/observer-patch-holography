# Which states are available for a wait?

**2a · PC-005056.** On the [same fourteen full records](RECORDS.md) of observer 19, we obtain **307 further comparisons**. Each compares the probability of a specified 100-bit string w with that of a single tick at use $D=D(w)$, at the same memory limit d. Of the new comparisons 151 are strict. The other 156 prove $P_d(w)\le1/4=P_d(0^{D-1}1)$ and leave equality open.

The preparation, receipt indices and autonomous predictor are as in [the first test](RECORDS.md). On bounded Level 202, seed 1486, observer 19 writes 1 for one outgoing triple between consecutive receipts from 8 and 0 for two. The 704 supported settings give the 14 strings below. The five positions of 1 are $(i,i+1,i+19,b,e)$ from one. All ranges are inclusive.

| i | b | e | D | New comparisons with $1/4$ | New strict comparisons |
|---:|---:|---:|---:|---|---|
| 20 | 43 | 47 | 48 | 24–31 | 32–40 |
| 20 | 45 | 51 | 52 | 26–34 | 35–41 |
| 20 | 47 | 55 | 56 | 28–37 | 38–43 |
| 24 | 53 | 63 | 64 | 32–42 | 43–49 |
| 24 | 55 | 67 | 68 | 34–45 | 46–51 |
| 26 | 49 | 61 | 62 | 31–41 | 42–54 |
| 26 | 55 | 62 | 63 | 32–41 | 42–51 |
| 34 | 57 | 61 | 62 | 31–41 | 42–54 |
| 34 | 59 | 65 | 66 | 33–43 | 44–56 |
| 34 | 61 | 69 | 69 | 35–45 | 46–56 |
| 38 | 67 | 77 | 77 | 39–51 | 52–62 |
| 38 | 69 | 81 | 81 | 41–53 | 54–64 |
| 42 | 65 | 77 | 77 | 39–51 | 52–70 |
| 42 | 71 | 78 | 78 | 39–51 | 52–66 |

This leaves 307 of the previous 614 pairs open here. The [second cut](HIGH.md) settles another fourteen. The records are tested individually. The predictor has one fixed joint distribution of bit and next state at each state and receives identical requests after initialization. The bounds make no assumption of independent trials across settings.

## Cuts at one half

For a fixed device let $q_j(s)$ be the probability from state s of the suffix $w[j:]$ after j bits, using zero-based offsets. Write $M_j=\max_s q_j(s)$. An owner of j is any state attaining that maximum. We have $M_j\le M_{j+1}$ by conditioning on one transition. The suffixes at offsets $0,\ldots,D-1$ are pairwise incompatible by the [suffix criterion](RECORDS.md#a-suffix-needs-room-in-a-state). Two strings are incompatible if they differ before the shorter ends.

Suppose $p=M_0>1/4$. Let t be the first index below D with $M_t>1/2$, setting $t=D$ if there is none. We try all cuts $0\le t\le D$. For each cut choose a block $w[a:b]$ of length $n=b-a\ge2$ ending by D. The notation omits the endpoint b. The block is a run of one bit followed by a single opposite bit, called its tick. Here a and b are arbitrary offsets, independent of the table's labels.

We will set aside states whose chance of the desired continuation is **strictly below** $M_a$ at **every** offset $a\le h<b$. There are two sources of such states.

* **Early.** Put $r=\min(a,\max(0,t-1))$. For each $j<r$ use the string $w[j:r]$ if incompatible with every $w[h:]$ for $a\le h<b$. Its probability at an owner of j is at least $M_j/M_r\ge p/M_r>1/2$ since $r<t$ when this list is nonempty. At that same state the desired continuation at h consequently costs at most
  $$
  1-p/M_r\le 1-p/M_a<M_a .
  $$
  The strict step uses $M_a(1-M_a)\le1/4<p$.
* **Late.** For $\max(b,t)\le j<D$ use $w[j:]$ if incompatible with **each** $w[h:j]$ for $a\le h<b$. It has probability $M_j>1/2$ at an owner of j. From there the conflicting initial part $w[h:j]$ costs at most $1-M_j$. The rest costs at most $M_j$ whatever state has been reached. Hence $q_h\le (1-M_j)M_j\le1/4<M_a$.

Take one copy of each selected string, discarding any proper prefix of another selection. The retained strings are pairwise incompatible, and their probabilities at their owners are all above half. Thus their owners must be distinct. Write f for the number retained. If $f\ge d$ this is already impossible, since even an owner at a cannot be among them.

## Conditioning on the first stop

Fix one such set of f states. Start at an owner of a. Stop upon first reaching the set by non-tick moves, before the next use, or on the first tick, whichever comes first. A tick wins even if its destination is in the set. There may also be paths that never stop.

If the set is reached first after j non-ticks, a successful continuation has probability strictly below $M_a$ for $j<n$, as proved above at $h=a+j$. For $j\ge n$ success is impossible.

For paths ticking first, condition on the [ordered last departures](README.md#conditioning-on-a-path-of-last-departures) through that tick. All pre-emission states lie among the $k=d-f$ remaining states. The non-tick matrix is the principal restriction to these k states. The terminal tick weight is constant on the chosen ordered path and cancels in the conditional law. Thus for $k<n$ the [positive excess estimate](README.md) bounds the conditional chance of ticking at n by

$$
C(k,n)=c_{\max(1,\lfloor k/(n-k)\rfloor)},\qquad c_s=(s/(s+1))^{s+1}.
$$

Indeed for a path with l distinct departure states the required excess is $n-l\ge n-k$. This argument still works when some transitions vanish. For this calculation **retain only states with a positive non-tick path to a tick before entrance**, allowing an empty path. Then all tick-first paths are unchanged. On this restriction the probability of staying on non-tick edges for k uses is uniformly below one, because at each retained state there is a positive chance of ticking within k uses. Its return series converge. Apply the calculation on each positive-weight ordered path directly, with the same upper bound using k states.

Let B be the probability of ticking before entrance. The total contribution of these paths to success is at most $B C(k,n)M_b$, since whatever the tick destination the suffix costs at most $M_b$. Paths that never stop give zero. All other paths together contribute strictly less than $(1-B)M_a$ if $B<1$. Thus success from an owner of a requires

$$
\boxed{M_a\le C(k,n)M_b}.
$$

This use of the conditional estimate charges only the mass of the paths that tick first. It does not add the early-entrance bound to an unconditional probability of ticking.

## Comparing at the same complexity

The test uses $d<D\le2d$. The [exact target](README.md) is $c_R$ with $R=\lfloor d/(D-d)\rfloor$. For a cut, any block with $k<n$ suffices in the following cases.

* If $a\ge t$, then $M_a>1/2$ while $C(k,n)<1/2$. If $b<t$, then $C(k,n)M_b<1/4$. Either is impossible under the starting assumption.
* Otherwise $p\le C(k,n)$. Comparing the integer index of C to R gives the weak or strict bound whenever it is at most R.
* If the indices agree, attaining $p=c_R>1/4$ forces $M_b=1$. All suffixes starting at $b,\ldots,D-1$ now have probability one at their owners. The owners are distinct and have zero probability of the continuations at all earlier offsets by suffix incompatibility. They also cannot be any early owner since $M_j>0$ for every j. We may therefore repeat the block test with **all** these $D-b$ states and the maximal early strings alone. If no state remains or the bound drops strictly, equality is impossible.

For $R=1$ we only exclude $p>1/4$ since that was needed to select the states. At $R>1$ exclusion of equality as well as larger values gives a strict bound on the optimum by compactness of the finite transition rows and continuity of word probabilities.

Run `python3 -IBS cuts.py` here. The [checker](cuts.py) reads the same records, skips every previously covered pair and tries every block and cut described above. It checks the number of additional pairs in each class. As controls it tests both bit conventions on single-tick records through length 15, which attain their own benchmark and therefore cannot have a strict bound.

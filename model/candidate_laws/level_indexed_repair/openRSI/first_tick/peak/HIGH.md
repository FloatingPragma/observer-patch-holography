# A second cut for the full records

On [observer 19’s fourteen records](RECORDS.md), fourteen more word and memory pairs satisfy the **strict** comparison with the single tick. This leaves 293 of the 307 pairs in [the previous open set](CUTS.md). Here $(i,i+1,i+19,b,e)$ are the five positions of 1 from one. The setting, local clock and predictor restrictions are unchanged.

[Across the three tests](RECORDS.md), the total is 295 + 151 + 14 = **460 strict** comparisons, **156** comparisons with equality undecided and **293** open. These are 909 distinct pairs of a word and a memory size below its deterministic complexity.

| i | b | e | D | Additional strict dimensions |
|---:|---:|---:|---:|---|
| 20 | 43 | 47 | 48 | 41, 42 |
| 20 | 45 | 51 | 52 | 44 |
| 26 | 49 | 61 | 62 | 55, 56 |
| 34 | 57 | 61 | 62 | 55, 56 |
| 34 | 59 | 65 | 66 | 57, 58 |
| 34 | 61 | 69 | 69 | 58, 59 |
| 38 | 67 | 77 | 77 | 65 |
| 42 | 65 | 77 | 77 | 71, 72 |

Keep the notation of [the first cuts](CUTS.md). The target is $c_R$ with $R=\lfloor d/(D-d)\rfloor\ge5$. Suppose $p=M_0\ge c_R$, so $1/3<p<1$. Now let t be the first offset below D with $M_t>1-p$, or D if none.

* **Late owners.** For $t\le j<D$, every other one of the first D suffixes has probability at most $1-M_j<p$ at an owner of j. Thus all these owners are distinct and none can own any earlier suffix.
* **Early owners.** For $j<r<t$ the prefix $w[j:r]$ has probability at least $p/M_r\ge p/(1-p)>1/2$ at an owner of j. Pairwise incompatible prefixes ending at r therefore have different owners. In particular, with $r=t-1$ if $t>0$, the number of distinct maximal early prefixes plus $D-t$ cannot exceed d. For $t=0$ the early list is empty.

Now try a block $w[a:b]$ consisting of one constant run and the opposite bit as before, using zero-based offsets and requiring $a<t$. Choose early prefixes $w[j:a]$ incompatible with each $w[h:]$ for $a\le h<b$, keeping distinct maximal prefixes. At such a prefix owner the desired continuation at h has probability at most $1-p/M_a<M_a$. Also set aside **all** late owners with $j\ge\max(t,b)$. By the first observation these states each give probability below p for every tested continuation, and are distinct from the early states. The previous restriction on the time of the first mismatch for late owners is unnecessary.

If these owners consume all d states, a maximizing start at a is impossible. Otherwise let k be the number left and $n=b-a$. When $k<n$, [conditioning on the first stop](CUTS.md#conditioning-on-the-first-stop) as before gives

$$
p\le M_a\le c_{\max(1,\lfloor k/(n-k)\rfloor)}M_b.
$$

This contradicts $p\ge c_R$ whenever $k<R(n-k)$. It also contradicts the assumption if $b<t$, since then $M_b\le1-p<2/3$ and every $c_j<1/2$.

The [integer replay](high.py) tests every cut t and reports only newly proved pairs. It also checks that the corresponding single-tick records through length 19 never give a false strict conclusion. Run it from this directory with `python3 -IBS high.py`.

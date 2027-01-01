# Which exterior did A and C hear?

**2a and 2b · [Two central apertures](../switch/aperture/PLAN.md) · [Short exact replay](trees.py)**

A and C can each identify the opening from **eleven answers from their own exterior**. Ten can agree. They can also tell whether the adjacent root last paid them from **two local receipts**, even for a tree of any depth past the root. On the complete tours this one bit suffices for the extra entropy of their own door after the entire branch reports its last doors.

That conditional entropy **increases with the endpoint's own work section at fixed work volume** for the full family of tree counts below. This rules out equal saturated values of entropy plus a positive multiple of work area at that endpoint across these two shapes. The interpretation of the section as a proper area remains open. It gives a separate test for a new drive. Measure the rate of the two-receipt answer on the same cuts. The work geometry alone would leave that rate open.

## Predictions on the two preparations

Use the registered 17,200,000-unit opening at 1. Before each entrance from P on A's receipt clock, read the preceding last issues with the trip cleared. A, B, C are 3, 0, 5. The root at A is 10, the one at C is 14. The selected door is P at A and the numbered collector at B and C. These are deductions from the two parent lists and the separated-trip rule. The [book check](../switch/aperture/check.py) tests the actual release. The small replay here reads no journals. A [separate test using the signed books](RECEIPTS.md) checks both endpoints at every entrance and gives a matched control at C.

The triples below count the endpoint's last issue to B, the selected door and the exterior, respectively. Split them by the adjacent root's last issue.

| Opening | Endpoint | Root paid this endpoint | Root paid elsewhere |
|---|---|---|---|
| First | A | 32,655 · 52,941 · 0 | 52,870 · 85,714 · 85,714 |
| First | C | 38,445 · 62,205 · 0 | 49,396 · 79,924 · 79,924 |
| Second | A | 37,392 · 60,504 · 0 | 48,298 · 78,151 · 78,151 |
| Second | C | 32,007 · 51,888 · 0 | 51,529 · 83,536 · 83,536 |

On the 309,894 and 302,496 entrances the squared work volume is $55/822$. From first to second, the conditional entropy in nats changes by $-0.019306723$ at A and $+0.019318703$ at C to within $2\cdot10^{-9}$. The respective sections shrink and grow. B's unconditional entropy rises by between 1.514 and 1.515 millionths of a nat at equal section area.

## A prediction from two receipts

Call either endpoint W and its adjacent root D. Mark W's receipts from D. D last paid W exactly when either of W's last two receipts has that mark. As in the [single neighbour test](MARKS.md), a return from D advances W to its first door after D. The next receipt advances W to the second. The third issue counting from that return pays D again. If D then pays W, a new mark has arrived by the cleared cut. Otherwise D's last issue has changed. A subtree can make D advance several times before W hears back. It cannot send a payment to W except through D. One recent mark position alone misses the case where W has advanced to the second door.

This is a test on W's own receipt history. If W is C the comparison to A's entrances is retrospective. W need not hear A announce them. The test assumes the root has issued and that no payment remains in flight at the compared cut.

## Counting any pair of exterior trees

Each worker has three numbered doors and advances one per receipt. Use a finite rooted tree at each endpoint. Each vertex has its parent door, up to two child doors and collector outlets filling unused places. A legal last-door list has no mutual payments. A later payment between two such neighbours would force one more issue before clearing. On a tree this excludes every internal directed cycle.

For one exterior write $T$ for its legal lists and $R$ for those where the root points to its parent, before imposing the parent's choice. A vacant child place has $(T_i,R_i)=(1,0)$. For the two child places,

$$
 R=T_1T_2,\qquad T=3R-R_1T_2-R_2T_1,\qquad
 \rho=\frac RT=\frac1{3-\rho_1-\rho_2}.
$$

The two subtractions forbid a mutual payment. Thus $1/3\le\rho<1/2$ for every nonempty finite tree. Put $a=3-\rho_A$ and $c=3-\rho_C$. Here $\rho_A$ is a fraction of exterior lists. The fraction of entrances where the root paid A is different.

Count every full legal list once. After summing the exteriors, A's three choices towards B, its selected door and the root have relative weights $1,1,a-2$ before matching B. C has the corresponding weights with $c$. Starting with $3ac$ and excluding the two central mutual payments gives

$$
 d=3ac-a-c,\qquad N=T_AT_Cd,\qquad \Delta=1/d.
$$

All three selected doors occur with frequency $\Delta$. The selected pairs B,C and A,B have frequencies $a\Delta,c\Delta$. The [work ruler](../../experiments/tidal_shape/reply_area/endpoints/README.md) gives midpoint sections $\sqrt{a\Delta}/8$ and $\sqrt{c\Delta}/8$ respectively at A and C.

**When does the full count apply?** For a returning tour on the thirteen workers let $t$ count complete turns, one issue to each door. Matching receipts gives $Lt=m e_A$ for $m$ entrances, with $L$ equal to three times the identity minus adjacency. It is invertible by the positive quadratic form from internal differences and exits. In both openings the replay exhibits an integer solution at $m=N$ whose entries together with $N$ have gcd one. Every period is therefore a multiple of $N$. Once all workers have issued, trip advance is deterministic on at most $N$ lists. The only possible cycle uses all of them. The depth bound below puts the registered window on that cycle. This uses separated trips, each of which terminates. An infinite trip would visit some worker infinitely often, hence every neighbour and eventually an exit. On other trees require a full census or check coverage separately.

### Each reader can predict the other two

Write $M$ for the mark that A's root last paid A. Let $v=\Delta(2c-1)$ and $q=\Delta(3c-1)$. Holding A towards B forbids one B choice. A selected exit permits all B choices. Counting C's compatible choices gives

| A door | $M=1$ | $M=0$ |
|---|---:|---:|
| B | $\rho_A v$ | $(1-\rho_A)v$ |
| Selected | $\rho_A q$ | $(1-\rho_A)q$ |
| Root | 0 | $(1-\rho_A)q$ |

A's marginal counts give $x=v/q$ and the ratio of root to selected counts. Hence

$$
 c=\frac{1-x}{2-3x},\qquad a=2+\frac{P(A\text{ paid root})}{q}.
$$

C exchanges $a,c$. B's frequencies towards A, its selected outlet and C are $\Delta((a-1)c,ac,a(c-1))$. Dividing its first and third frequencies by its second gives $1-1/a$ and $1-1/c$. Thus each reader's three counts on the matched cuts predict both return tables, including the held-out readers' answers.

Fixing all the lists on A's side affects A's permitted choices only through $M$. For the uniform census this makes A's door independent of its entire adjacent exterior given $M$. A grouping that merges a return with any nonreturn loses information since the probability of A paying its root then differs. As in [the four-reader comparison](MARKS.md), the difference between conditioning on this bit and conditioning on all those doors is a nonnegative conditional mutual information. It vanishes at the census. Its first derivative also vanishes on any differentiable two-sided variation of that fixed support. This compares specified reports. A's complete local book records the issue directly.

## A fixed-volume sign test

The counting formula even permits arbitrary positive weights on pairs of exterior lists if each pair gives all its legal central completions equal weight and the work determinant holds. To see this, normalize the exterior weights before completing the centre. Let $i,j$ be the two return indicators. With both held fixed the number of central completions is $3(3-i)(3-j)-(3-i)-(3-j)$. The selected pair frequencies divided by the triple frequency give $a=3-\mathbb E i$ and $c=3-\mathbb E j$ in this normalization. The total divided by the triple count is $3ac-a-c+3\operatorname{Cov}(i,j)$. Requiring $1/\Delta=3ac-a-c$ forces independence of these two binary indicators under the exterior weights. Thus the return table holds with $\rho_A=3-a$ even for this larger class.

At fixed $\Delta$ use primes per unit of $a$. Then

$$
 c'=-\frac{3c-1}{3a-1},\qquad
 v'=2\Delta c',\qquad
 p=P(M=1)=(3-a)(5c-2)\Delta .
$$

At the census the two conditional door distributions are proportional to $(x,1,0)$ and $(x,1,1)$. For **any** change of the joint table on this support,

$$
 \frac{d}{da}H(A\mid M)=-v'\ln x-p'\ln\frac{x+2}{x+1}.
$$

Indeed each joint probability derivative multiplies minus the logarithm of its conditional probability. This identity uses only the two measured rates $v',p'$. It does not assume the conditional odds stay fixed.

For the tree counts $-p'=\Delta(5c-2)-5(3-a)\Delta c'>8\Delta$. Throughout $2<a,c<3$ we have $-v'<16\Delta/5$, $1/2<x<1$, $\ln(1/x)<\ln2<2\ln(3/2)$ and $\ln((x+2)/(x+1))>\ln(3/2)$. The positive second term dominates. **Conditional entropy increases strictly with A's work area.** Exchanging A and C proves the same local sign for C. The formula is strictly monotone along the algebraic fixed-volume arc, so it compares any two full tree censuses at equal volume without a continuously tunable tree.

For the ordinary door entropy, $H'(A)=\Delta c'\ln((a-2)^5/x^2)$. Along the arc between finite nonempty trees, $a-2\le2/3$ and $x\ge3/5$, so this too is positive. At B set $z=a+c$. At fixed $d$ its largest frequency $(d+z)/(3d)$ increases with $z$. The other two sum to the remainder and differ in magnitude by $\sqrt{z^2-4(d+z)/3}/d$, also increasing. The smallest therefore decreases. Strict concavity of Shannon entropy under mixing implies B's entropy decreases strictly with $z$. The second opening has smaller $z$.

**If both branches report**, conditioning on all exterior last doors is equivalent to conditioning on the two bits. For $i,j\in\{0,1\}$ let $L_{ij}$ be the sum of the row $(5-2j,8-3j,(1-i)(8-3j))$ times the entropy of that normalized row. The conditional entropy is $\Delta\mathbb E L_{ij}$ with independent exterior means $r=3-a$, $s=3-c$. Its derivative divided by $\Delta$ is

$$
 \mathbb E_j(L_{0j}-L_{1j})-
 \frac{8-3s}{8-3r}\mathbb E_i(L_{i0}-L_{i1}).
$$

The two differences in the first expectation exceed 13 and 8, respectively. The two in the second are below 9 and 4. The replay encloses each logarithm by a rational series. Dividing the first expectation by $8-3s$ gives more than $3/2$, and dividing the second by $8-3r$ gives less than $9/8$. The sign persists.

**Control.** The central work frequencies alone need not enforce equal completion weights. Keep the entire changing central table but hold $p$ at its census value. Whenever A did not pay its root, assign a fraction $p/(v+q)$ to exterior lists with a return. Split uniformly within each allowed return group. Leave the other side's conditional law unchanged given the central doors. This stays positive near the reference and preserves all central frequencies. Under this control $p'=0$ and $H'(A\mid M)<0$. A new physical drive could distinguish the two descriptions by measuring the two-receipt return frequency along with the direct doors. Neither proper area nor a physical infinitesimal variation follows from the two preparations.

## Eleven answers identify the opening

When W pays its root, record whether the excursion returns to W. The next receipt at W is from the root exactly for a return. At a cleared cut a last issue to the root with no following receipt counts as a loss. That last convention uses clearance. No receipt in flight may be treated as a loss.

Suppose $\gcd(T,R)=1$. After every branch worker has issued, one input advances the branch among at most $T$ legal lists. On a returning cycle with $m$ inputs let the root make $b$ complete turns. Its children each receive $b$ inputs. Inductively the fraction returned by each child during complete turns is $\rho_i$, starting with zero for an outlet. Thus $3b=m+b(\rho_1+\rho_2)$ and $b/m=R/T$. The period is a multiple of $T$, so there is one cycle using every legal list. Its binary answer word is primitive since a nontrivial repetition divides both its length and its number of ones.

There is a small construction independent of the door orders. Coprimality of $T,R$ forces each child's pair coprime and the two child lengths coprime by the counting recursion. Between consecutive root returns the root uses each other door once. Each child loss consumes one extra input. Therefore at turn $j$ append $2-b_1(j)-b_2(j)$ zeros followed by a one, where $b_i$ is the child's cyclic answer word or a single zero for an outlet. Run $T_1T_2$ turns. Independent rotations of the two words amount to one common shift of the turn index by coprimality. This proves the construction up to rotation.

| Opening | Side | $T$ | $R$ | Answers for every branch door | Receipt marks for every branch door |
|---|---|---:|---:|---:|---:|
| First | A | 55 | 21 | 54 | 161 |
| First | C | 377 | 165 | 125 | 374 |
| Second | A | 55 | 24 | 22 | 65 |
| Second | C | 368 | 141 | 153 | 458 |

At each side the two possible words have **no common eleven-bit substring**, counting cyclically. Their only common ten-bit substring is `0101001010`. Thus a reader knowing its side can identify the opening without knowing the door orders. With the ordered chart supplied, a unique rotation determines all the branch doors. The table gives the first length with $T$ distinct substrings. Each preceding length has fewer, and all rotations occur on the census. Identical sibling trees can defeat such a claim without the coprimality condition. At a root with two leaf children, exchanging the two distinct leaf phases upon a root return leaves every subsequent answer unchanged, and the same ambiguity holds on the periodic past.

For the raw receipt marks each branch answer occupies every third slot. One positive mark identifies the alignment. Successes are at most three branch inputs apart, since the other two root doors can each take at most one input before the next root return. At most seven unmarked receipts trail the latest success at a cleared cut. For the lengths $k$ here, $3k-1$ marks thus reveal $k$ answers. If the newest answer slot lies two marks back, the last issue went to the root, and the implicit last answer is zero. Otherwise all $k$ slots are present. With $3k-2$ marks and the newest slot one mark back only $k-1$ answers are visible. That alignment is legal for every branch list, since W then uses its second door after the root. Thus **32 receipt marks** identify the opening and 31 can agree. These are consecutive binary histories with no extra entrance number or initial hands.

By entrance 8,193 there have been at least $\lfloor8192/3\rfloor$ branch inputs at A and $\lfloor8192/27\rfloor$ at C. Each step down the tree gives at least one input per three at its parent. Depths from the respective roots are at most three and four edges. Hence 27 or 81 initial branch inputs suffice for every worker to issue. Enough later inputs remain even for the longest required histories.

Run `python3 -IBS trees.py` here. It enumerates the central choices and the four isolated branches, with at most 377 lists per cycle. It checks all cyclic door orders with the parent slot used as origin, the exact ambiguity lengths, the parent-list predictions and the entropy bounds. No native acquisition or full journal replay enters these deductions.

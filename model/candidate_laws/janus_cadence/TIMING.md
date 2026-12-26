# Which contacts can change two periods together?

A patch of observers can compare two products of its own reports. One pattern takes four entries to repeat, the other five. Can both take twice as many entries at this patch while a distant patch sees the original periods? Even if they can, would that tell the observers how long a signal takes to return?

[Janus Cadence](README.md) is an experimental relative of Janus, the reference law. The final law is open. These are calculations on the [rule](law.py). The [settled readings](README.md#settled-readings) test them on finite books.

## 1 · What to remember

Use bits for signs, with one for a negative sign. Each home reads the product of first signs on its three pages. Let $y_t$ list these readings at local position $t$ after launch. The preparation supplies a common launch event and $y_{-1}=y_0$. An immediate contact acts at both ends on a difference between the two latest bits. Each action toggles the earlier bit used to write the next word. If all contacts are immediate, with binary incidence matrix $D$ and $L=D^\top D$,

$$
y_{t+1}=y_{t-1}+L y_t,\qquad
[(1+z^2)I+zL]Y(z)=(1+z)y_0,\qquad Y(z)=\sum_{t\ge0}y_tz^t .
$$

This formal series specifies coefficients even beyond the end of a book. Only positions 0 through 10 on 80 homes and 0 through 4 on 20 homes have launch readings. The index matches ordered records, without reference to how the work was scheduled.

**Work backwards.** Restrict attention to an identical causal linear filter on each stored contact. It reads the differences from launch on, starts at rest, and emits the same action at each end. Write its series as $K(z)$, so an input at position zero contributes $K_j$ to the action at position $j$. Ask for a uniform region where *every* launch repeats each sample $k$ times, for an integer $k>1$. This requirement concerns only the products. On a wholly stored graph the required series is $(1+\dots+z^{k-1})Y(z^k)$. This is a design equation for the filter. An opening on these spheres need not realize a wholly stored graph.

Substitution into the preceding equation gives

$$
z K(z) = \frac{z^k(1+z^2)}{1+z^{2k}},\qquad
K(z)=\frac{z^{k-1}}{(1+z+\cdots+z^{k-1})^2}.
$$

Indeed multiply the proposed response by $(1+z^2)I+zK(z)L$ and require $(1+z)y_0$ for every input. The scalar term sets the multiplier of the original inverse response. Comparing the coefficient of a nonzero off-diagonal entry then fixes the filter. The series are over the two-element field. The same argument applies to readings on a common invariant subspace with nonzero $L$ there, by cancelling the common invertible response matrix and using that $L$ is nonzero.

**A lower bound within this class.** For the full series put $d=2(k-1)$, the degree of the denominator. Any two different input strings of length $d$ must leave different memory states. Otherwise continuing both with zeros would make the difference of the output series a polynomial. That difference is $K(z)P(z)$ for a nonzero polynomial $P$ of degree less than $d$. Since the denominator is coprime to the numerator, it would have to divide $P$, which is impossible. At least $2^d$ states are necessary for the filter on arbitrary input streams. This argument concerns the specified filter. A restricted set of reachable histories on one screen need not require so many states.

For $k=2$ the required response $z/(1+z^2)$ sends inputs $a,b,0,0$ to outputs $0,a,b,a$. The last two distinguish four states even in four actions. The two-register update

$$
(a,b)\longmapsto (b+d,a),\qquad \text{emit }a
$$

for latest disagreement $d$ attains the bound. The four states reached by two inputs have fixed outputs on either next input. In a four-state realization the two future outputs under zero continuation label the state. After any history they determine the entire zero continuation by alternation. Adding the new input therefore forces this update up to renaming. Immediate action needs a separate state since its output changes with the current input. The cost excludes page history, the preparation and the other Janus machinery. The minimum applies only to this class of contact filters.

## 2a · Select two readings

Write $u$ for the opening bits. A different opening at the ends of a contact selects storage. Put

$$
S=D^\top\operatorname{diag}(Du)D,\qquad F=L+S .
$$

Here $S$ takes differences only on stored contacts, $F$ only on immediate ones. For $G$ the inverse below, the response from a launch is

$$
G(z)=\left[(1+z^2)I+zF+\frac{z^2}{1+z^2}S\right]^{-1},
\qquad Y(z)=(1+z)G(z)y_0.
$$

The constant matrix of the expression being inverted is the identity. Its symmetry gives reciprocity at every position. An added action at one home at position $j>0$ has response $z^j G$ on that column, since the special repeated initial value belongs to the launch only.

On the 80-home chart find two masks within four contacts of a centre. A mask selects authors whose products the patch multiplies. Solve

$$
(L^2+L+I)v=0,\qquad L^2 w=0 .
$$

At centres 0 and 58 each equation has one nonzero choice. The [reader](readings.py) constructs them independently. The first comparison uses the [Echo mask](../janus_echo/CLOCK.md) with its second component changed from adjacency to Laplacian. Each patch reads $(v,Lv)$ and $(w,Lw)$, thirty authors in total. The two patches have no authors in common. Within one patch the instruments share authors. The eight masks are linearly independent. Under independent fair launches their eight initial bits are independent. This says nothing about independent physical mechanisms.

For launch pairs $(a,b)$ and $(c,d)$ the immediate dynamics give

| Pair | Sequence before repetition | Activity |
| --- | --- | --- |
| First | $(a,b), (a+b,a), (0,0), (a+b,a), (a,b)$ | Period five unless both inputs vanish |
| Second | $(c,d), (c+d,d), (c+d,d), (c,d)$ | Period four if $d=1$, constant otherwise |

Apply the recurrence to each mask to obtain the table. The preceding and current pair then repeat. Under a doubled response each successive pair occurs twice. Given the launch pair from the first instrument, its next reading distinguishes the two rates whenever the pair is active. Use this decision to predict the first component of the second instrument given only its initial pair. A quiet first pair carries no rate. Activity of both has probability $3/8$ under independent fair launches. The two periods are commensurate and the recurrence has a classical explanation.

## 2b · Solve for a local change

Require the stated rate on *both components* of each pair for every launch. For each of the four masks $m$ at 0 require $Sm=Lm$. For each at 58 require $Sm=0$. These conditions are necessary already at position one by $y_1=(I+F)y_0$. They suffice because each pair spans a subspace closed under $L$, and on that subspace the inverse response above reduces to the doubled or immediate formula. No common rate is assumed on other readings.

The conditions are linear in the eighty opening bits. The [solver](design.py) computes the columns from single opening reversals and eliminates the target against them. A dependency on the columns gives a free change of opening. The target relation gives one solution. Require both readings at 58 to retain their rates in every row.

| Doubled at 0 | Solutions | Fewest negative openings | Choices at that cost |
| --- | ---: | ---: | ---: |
| Four only required | 512 | 15 | 64 |
| Five only required | 512 | 10 | 1 |
| Both | 16 | 15 | 2 |

The [two minima](PLAN.md) are A and B. The minimum for five alone is C. Thus checking one clock can select a cheaper preparation that fails the second. With no condition at 58, doubling both pairs at 0 imposes 38 independent binary constraints. Exact doubling in this all-launch sense at 0 has probability $2^{-38}$ for independent fair opening products. With the far constraints the probability is $2^{-76}$. An individual trace can agree by chance much more often. These clocks require special preparation.

## Why every passive self-return ties

In the two minimum preparations the same combinations of signs enter both clocks. Even a sender at any other home that launches one impulse and reads its own product at every later position cannot distinguish the two. The proof uses the symmetry and binary arithmetic of the response.

Let $H=G^{-1}$. On this trivalent graph the vector of diagonal entries of $S$ equals $Lu$. Direct evaluation from the two sets of marked homes gives $Lu=v+Lw$ at centre 0 for both. Hence the vector of diagonal entries of $H$ is a common scalar combination of the all-ones vector and $v+Lw$. The response $G$ agrees between A and B on each of these vectors. For the first vector both contact operators vanish. For the second, both clocks have the doubled response.

Since $G=G H G$ and $G$ is symmetric, all off-diagonal terms of $H$ cancel in pairs when forming a diagonal entry. Thus

$$
G_{ii}=\sum_j G_{ij}^2 H_{jj}.
$$

For any constant binary vector $b$, $\sum_j G_{ij}^2 b_j=((Gb)_i)^2$. Apply this separately to the two vectors in the diagonal of $H$, keeping the scalar coefficients outside the squares. Every diagonal series therefore agrees. Multiplication by $1+z$ gives the same passive launch returns. The tie even extends to a launch mask read back with that same mask, because the off-diagonal terms cancel again. Complete books contain other readings that can separate the two.

## 2a · What reaches the signed turns?

The [Janus entropy calculation](../janus/MODULAR.md) uses turns between successive signed directions. Can the two clock preparations change that reading? In Janus Cadence, reversing a pole negates both reports $x,y$. The verdict $w=xy$ and the next input $wq$ stay the same. By induction the entire list of requests and verdicts is unchanged at fixed draws, even if a detector fires. The result holds for **any** choices of pole reversals, including choices that use arbitrary past reports. The initial directions, requests, pole axes and pattern of delivery must be held fixed.

Consequently any reader of these turns on a fixed list of pages has exactly the same output in the paired runs. The invariance also holds in distribution under a common draw law. This covers the counts of straight, acute and obtuse turns and a fixed score made from them. It does not import the reference law's distribution on full words into this experiment. A rule seeking a source response in these particular turns must change something beyond pole orientation, or explain a change of which pages the observer reads.

**A local countercheck.** The incoming words can still reveal different information. At home 23 read the first products after launch from 20, 21 and 22 in that order. They arrive at position two. Put three independent fair bits $a,b,c$ at 28, 36 and 37. Set every other launch bit to zero. At the first change only immediate contacts act. The immediate neighbours outside the four homes at 23 are

| Author | A | B |
| --- | --- | --- |
| 20 | none | 28 |
| 21 | 30, 37 | 30, 37 |
| 22 | none | 36 |

The received triple is $(0,c,0)$ on A and $(a,c,b)$ on B. Its entropy at fixed opening is one bit versus three. Equivalently, on B the observer recovers all three bits. On A each outcome leaves four preparations tied in this reader. The probabilities come from taking the eight launch choices equally often. This is an entropy of a specified outcome, with no identification as stress or total book entropy.

The [reader](turns.py) checks all eight preparations against the [plan](PLAN.md#2a--does-the-change-reach-the-recorded-turns). The [receipt](turns.json) covers all sixteen settlements. A separate audit compares all 23,040 pairs of authored pages in the two arms. That check uses matched draws. The local reader gets only three received words.

## A return that separates the two

A contact joins homes 20 and 23. Its endpoints disagree at opening in A and agree in B. Its first off-site response occurs at position $p=2$ or $p=1$ respectively. For the stored case a two-step immediate path could interfere, but these neighbours have no common neighbour. The leading coefficient of $G_{20,23}$ is one at that same position.

After seeing its first negative product the responder reverses one pole $b$ entries later, once. This changes its product without changing the reset direction. The difference at the sender has series $z^{p+b}G_{20,23}$, first visible at $2p+b$. The local reader only needs the position of the first difference from the passive return. A wait of one gives five versus three. A wait of two gives six versus four. The response distinguishes those preparations with a known detector. An extra two entries of unreported waiting can imitate the first-arrival difference. This is a test of a signal and apparatus on the same records. The time of flight in physical units remains open.

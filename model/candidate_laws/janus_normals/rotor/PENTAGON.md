# Can another read leave every page probability unchanged?

**Janus Normals · early prefix · 1, 2a and 2b.** Yes, if the questioner can use the two older pages before asking. Five equally likely choices suffice and fewer cannot work in the class below. The same marginal distribution can coexist with loss of the earlier signal. The final law remains open.

[Plan](PENTAGON_PLAN.md) · [Local operation](pentagon_kernel.py) · [Reader](pentagon.py) · [Checks](test_pentagon.py)

## 1 · What crosses the contact?

At the last exchange between 0 and 8, send the two earlier pages from 0 to 8 **before** 8 asks. Previously they arrived after the verdict. The two pages use their original six signed pulses. The request, two reports and confirmation still use four. This local permutation leaves the other slots unchanged, for 21 pulses per home before collection. It creates no dependency on another terminal exchange. On a return, 8 can use its own first signed answer $u$ since 0 could only perform the middle exchange after its receipt. On a local input the first page in the prefix gives $u$. In both cases the second page gives $r$. No new memory outside the existing prefix is needed for these inputs.

Retain the [ordinary turn](RETAIN.md) and draw its private probe for the actual new question. If $r$ is axial, ask along $u$. Otherwise take the five directions on the same side of $u$ with the same projection as $r$. Starting at $r$, walk to the adjacent member in the sense $r\times u$. Choose an offset using one of five equally likely tickets, with a separate fair orientation for the line.

| Position of $r$ | Offsets |
| --- | --- |
| Positive ring | 0, 0, 1, 1, 3 |
| Negative ring | 2, 2, 4, 4, 3 |

The control uses the positive list for both rings. Either operation takes the earlier answers as inputs to the question. This is a causal change to the apparatus. It cannot establish the independence of detector settings.

## 2a · Why the whole page agrees

At fixed $u$, the prior on $r$ is $(1+u\cdot r)/12$. The axial line has probability $1/6$ and only $+u$ occurs there. For each of the other five lines the conditional sign $S=\operatorname{sign}(u\cdot r)$ has mean $d=1/\sqrt5$.

Orient the new question along the same side as $r$. By the [finite turn calculation](README.md#integer-check) the three projections on the turned direction for offsets $(0,1)$, $(2,4)$ and $3$ are

$$
e=(2+\sqrt5)/5,\qquad f=(2-\sqrt5)/5,\qquad -3/5.
$$

The first pair is nearest the turned direction. Reverse the question when necessary to score the signed answer toward $u$. The mean new ring sign given $S$ is

$$
\mathbb E[S'\mid S]=\frac{4\sqrt5+5S}{25}=d+(S-d)/5.
$$

So the mean remains $d$. For each given sign the previous line is uniform on the five oblique lines. Each offset permutes these lines. Consequently the new line remains uniform even at fixed previous sign, and the same mean $d$ holds on every new oblique line. The axial response is still certain and the orientation of the question is fair. Therefore for every signed question $Q$ the answer $w$ has mean $u\cdot Q$. Pole reversal gives equal probabilities to the two report pairs at any verdict of positive probability. The complete distribution of $(Q,w,x,y)$ is that of an ordinary direct read of $u$. This proof concerns one page at a time. Two successive pages reveal the adaptation.

### Why independent questions cannot do this

An axial question must have the certain answer along $u$. Only $r=u$ can give it under the specified turn. Its prior probability already equals the required axial probability. Thus the question is axial exactly at $r=u$ up to events of probability zero. The [positive lower bound on every conditional request](FEEDBACK.md) used for a different objective is impossible here.

For a rotation covariant choice of line using $n$ equal tickets and no additional randomization of the line, let $a_\pm,b_\pm,c_\pm$ count tickets for the three offset groups on each ring. Write $h_\pm=2(a_\pm+b_\pm)-3c_\pm$ and $k_\pm=a_\pm-b_\pm$. The two group means before scoring toward $u$ are $(h_\pm+\sqrt5 k_\pm)/(5n)$. Equating the average signed projection to $d$ gives two integer conditions,

$$
h_+-h_-+k_++k_-=0,\qquad h_++h_-+5(k_+-k_-)=10n .
$$

Since each triple sums to $n$, the second requires $10(a_++b_-)=16n$. Five divides $n$. At five the two solutions for the groups are $(4,0,1),(0,4,1)$ and $(4,1,0),(1,4,0)$. The first permits equal shares on each of the two reflected pairs. The tickets are an apparatus choice. The lower bound excludes neither unequal ticket probabilities nor a different probe.

### Persistence of which measurement?

If the comparison is repeated with the same $u$, the axial indicator never changes. It distinguishes a permanent class of the record. On the oblique class the expected excess of the ring sign over $d$ decays by exactly $1/5$ per read. The [transition check](test_pentagon.py) finds strictly positive three-step probability between every ordered pair of the ten oblique directions. Those ten directions therefore forget their initial distribution. The conserved page law and axial class do not establish particle identity. The repeated chain is a calculation. The settled experiment tests one transition from the middle to the last page.

## Can another finite ticket policy keep a signal alive?

The following bound holds even without rotation covariance. Keep a fixed $u$. At each read the choice of line may depend on the current signed direction and on the step through a preassigned sequence of policies. Require rational line probabilities and the same complete one-page law at every step. Keep the fresh answer operation fixed. Exclude extra memory, including knowledge of earlier answers once the current signed direction is given.

On the oblique class, let $B_+,B_-$ be the five by five line transition matrices for positive and negative inputs. For a fixed column the uniform line marginal requires the two column sums weighted by $(1\pm d)/2$ to add to one. Rationality and the irrationality of $d$ force both column sums to be one. Thus both matrices are doubly stochastic.

At each target column group the incoming probabilities by the same offsets as above. Write $a,b,p$ for the near, middle and opposite sums from positive inputs. Write $x,y,q$ for the corresponding sums from negative inputs. The same two equations now hold per column with $n=1$, since each target must have the correct sign probabilities. They give

$$
a=4/5+p-q,\quad y=4/5-p+q,\quad b=1/5-2p+q,\quad x=1/5+p-2q.
$$

Nonnegativity implies $|p-q|\le1/10$ and $0\le p,q\le1/5$. Hence $a,y$ are between $7/10$ and $9/10$. Each entry of either matrix is at most $9/10$.

Put $B=(B_++B_-)/2$. For any pair $I$ of source lines there is a target whose two near sources are exactly $I$ if the pair is adjacent. Otherwise there is a target whose two middle sources are exactly $I$. Those source sets are disjoint at that target. The column of $B$ therefore takes at least $7/20$ from $I$ and at least $7/20$ from its complement. For any target pair $J$,

$$
B(I,J^c)=B(I^c,J)\ge 7/20
$$

where the notation sums entries. Equality between the two sums uses double stochasticity. The bound uses the special column on whichever side contains it.

For two successive policies let the second average be $\widetilde B$. Any row of $B_s\widetilde B$ assigns at least $7/200$ outside any pair. Indeed the smallest two escape probabilities of $\widetilde B$ sum to at least $7/20$ and the earlier row puts at most $9/10$ on the smallest. Thus any two rows overlap by at least $7/200$. On five lines either a set or its complement has size at most two, so their total variation distance is at most $1-7/200$.

Every oblique verdict has both signs with probability at least $(1-e)/2$. Each signed transition therefore contains weight $1-e$ of the kernel that chooses the line as usual and sets a fair sign. Taking this part twice gives exactly the line product just bounded with a final fair sign. The full two-read channel contracts total variation by a factor at most

$$
1-\frac7{200}(1-e)^2<1.
$$

This rules out an indefinitely preserved phase in the current oblique direction throughout the stated class. It includes every finite equal-ticket policy, even if the policies change between reads. It leaves the axial indicator, a larger memory, shared histories and more general probability rules open.

### With arbitrary probabilities, can a fixed policy sustain a period?

No, on these ten directions. For one fixed Markov rule preserving the whole page distribution, every oblique state has positive stationary probability and belongs to a recurrent class. The two signs of each line share a class and the same cyclic layer in it. Indeed every transition to that line gives positive probability to both signs. The cyclic layers of a recurrent class have equal stationary mass and hence equal numbers of lines.

If a layer consists of just one line, the next layer also consists of one. Both signs of the first must send all their mass to that next line. Its mean sign toward $u$ would be $d$ multiplied by one of $e,f,-3/5$, all strictly below 1. This contradicts stationarity on the next line. Thus every layer contains at least two lines. A period greater than one consumes at least four of the five lines. Four would leave a forbidden singleton and five is prime. Hence every class is aperiodic. This excludes a persistent oscillation in the current direction. It does not exclude distinct stationary classes for this larger family.

## 2b · Prepared questions and measured replies

The [records](pentagon.jsonl) cover 2,048 paired openings from 53400000 on 20 homes and 4,096 from 53500000 on 80. The endpoint collectors at 0 and the last home agree. The two arms have identical first and second pages. Each row below uses every home. In the last two columns, keep the 9,377 and 75,756 negative oblique inputs respectively. Orient the verdict toward $u$. A near question is at offset 0 or 1.

| Homes | Rule | Mean $u\cdot t$ | Signed verdict | Axial fraction | Near fraction on negative ring | Signed verdict on negative ring |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 20 | Five tickets | 0.33399 | 0.53901 | 0.16812 | 0 | 0.16178 |
| 20 | Control | 0.26013 | 0.37388 | 0.16812 | 0.79791 | −0.55956 |
| 80 | Five tickets | 0.33300 | 0.53935 | 0.16606 | 0 | 0.16374 |
| 80 | Control | 0.25871 | 0.37323 | 0.16606 | 0.79900 | −0.55481 |
| | Five tickets predicted | 0.33333 | 0.53934 | 0.16667 | 0 | 0.15777 |
| | Control predicted | 0.25963 | 0.37454 | 0.16667 | 0.8 | −0.55777 |

All 20 planned intervals include their predictions. The simultaneous 95 percent half-widths in table order are at most 0.01807, 0.01807, 0.00904, 0.01889 and 0.03776 on 20 homes, and 0.00639, 0.00639, 0.00320, 0.00665 and 0.01329 on 80. These bounds condition on the first pages. At fixed inputs the scores have the same predicted means by symmetry. The private middle draws, question tickets and last probes are independent across homes under the stated model. The two last scores also condition on membership of the negative ring. No independence between paired arms is assumed.

On all 368,640 paired home readings the axial indicator agreed between the middle and last page in both arms. With [independent last questions](RETAIN.md) the two indicators would instead disagree with probability $5/18$. Changing the negative list altered the final line, hence also the signed direction, on 7,482 and 60,529 matched cases. They include 742 at 0 for returns to 8 and 714 at 12 for returns to 4. These counts compare executions. The separate setting and verdict predictions in each arm use only the shared records.

## Replay

Set KERNEL to the [pinned directory](../RESULTS.md#replay). The Collider follows positive adjacencies. The Python settlement sorts the pentagon by oriented angles. An initial comparison exposed an exchanged projection in the angle calculation. Correcting it restored agreement before collecting the panels. The [checks](test_pentagon.py) verify the complete order of each transmitted prefix and compare all directed pentagons against the native signs.

Each digest covers the complete output lines of one arm. The two rows of totals give the axial count and signed sum, the oblique signed sum, the negative ring count, near count and signed sum. The two counts per home give changes of final line and of signed direction.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.rotor
d=model/candidate_laws/janus_normals/rotor
python -B -m "$m.pentagon" "$KERNEL" | diff "$d/pentagon.jsonl" -
python -B -m "$m.pentagon"
OPH_REPLAY_KERNEL="$KERNEL" python -B -m pytest -q -W error --confcutdir="$d" "$d/test_pentagon.py"
~~~

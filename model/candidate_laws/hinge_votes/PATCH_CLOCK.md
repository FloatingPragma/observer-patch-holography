# Can correcting the reports give a patch its clock?

[Hinge Votes](README.md) · [Plan](PATCH_CLOCK_PLAN.md) · [First reports](CORRECTION.md) · [Calculation](patch_clock.py) · [Counts](patch_clock.json) · [Checks](test_patch_clock.py)

**The full first reports of any fixed set of homes have equal weights on their support under fair independent opening sides.** This remains true when they keep all later answers determined by those reports. On Level 0 home zero alone sees unequal weights. Changing the odds of one corner changes its entropy to first order. Restoring at most three signs removes that entire slope. The [clock of a ball](../FRAME.md#what-every-observer-has) and the final law remain open.

## 1 · What correction preserves

Hold the repair tree and the addresses fixed. Write a side by one bit and use addition modulo two. Every opening failure is a sum of side bits and a fixed orientation bit. Reversing a tree side adds the current failure bit. Thus every settled sign is affine in the opening. The launch reflection leaves its input unchanged. At the first reception the sign of a word is the settled sign of its sender and the magnitude less two is an opening failure bit. They can be read separately.

For any chosen homes let $X$ contain their first reports in full. Their bits have the form $X=As+b$ in the opening bits $s$. For $e$ sides and rank $r$, each possible $X$ has exactly $2^{e-r}$ openings. The same count applies to any affine restrictions after allowing for the new rank. This is a property of the specified fair ensemble. It need not hold for a seed generator, a bias, a selection by the size of a reading or the [prepared clock pattern](PHASES.md).

At each home the magnitude in row $i$ on side $i$ gives its own $q_i$ because that side touches the corner. The incoming signs fix the outgoing signs by opposition. The two retained entries at row $i$ after the launch are $-q_{i+1}$ and $q_{i-1}$ in some order. A home can therefore compute its next replies from its first report. Repeat inside the set, dropping one outside layer at each reception. In particular a ball of first reports of radius $k$ fixes the centre through group $k+1$. The [checks](test_patch_clock.py) predict the next group at every home on Levels 0 through 2.

Adding these replies gives $(X,f(X))$. Each answer still has the same number of openings. This applies to any deterministic additions that keep $X$ and to lossless correction within its [fault budget](CORRECTION.md). It says nothing about the statistics of the faults. The comparison pools actual delivered first reports at fixed addresses. The law has yet to supply automatic copying of every earlier report to every home in the ball.

## 2a · What one home forgets

Condition on home zero receiving nine $+2$ words at its first appointment on Level 0. Take the other three reports from homes 1, 5 and 2. Call home zero's second report $Y$. The first appointment at home zero has rank nine. The four reports together have rank eighteen on thirty sides. The restriction therefore leaves 512 equally likely joint answers, each with 4,096 openings.

Here is a second count using the delivered words. The centre fixes six corner bits to zero and three signs. Each neighbour has two other senders. Their six signs vary freely since these nine contacts form a tree and reversing all three sides of any home preserves every settled vote. The exterior corner pairs in neighbour order are $(6,7),(7,8),(8,6)$. Their three bits vary freely by the [even mask construction](README.md), since unobserved corners can absorb the parity. The nine remaining choices give $2^9$ answers.

At one neighbour write $u,v$ for the exterior bits and $a,b$ for the two incoming exterior signs. All three of its own launch values are two. Its ratio after one reception is $s=1+(u+v)/12$, since each marked exterior replaces a square of four by nine in a total of sixty. The retained pair sums to zero. Order its rows by the unchanged row and the two exterior positions. Its reply to the centre is

$$
2\mathbf 1+\frac{2}{3+2s^2}(r,\ r+ua,\ r+vb),
\qquad r=-2+2(a+b).
$$

Enumerating the sixteen inputs gives fifteen distinct triples. Only $u=v=0$ with $a=-b$ gives a tie. Hence $Y$ determines the three exterior bits. Each tied neighbour loses one sign. Given $j$ ties the number of joint answers is exactly $2^j$. The signed first word on the first exterior contact of each tied neighbour resolves them. Three bits are necessary in the worst case because one reply has eight explanations.

| Tied neighbours | Distinct second reports | Joint answers |
| ---: | ---: | ---: |
| 0 | 360 | 360 |
| 1 | 60 | 120 |
| 2 | 6 | 24 |
| 3 | 1 | 8 |
| Total | 427 | 512 |

All 427 remain distinct at 48 fractional bits. The extra signs require a comparison with other homes. This calculation gives no time by which the signs could arrive.

## 2b · A response caused by missing signs

Reweight the same conditional openings by $1+t(2u-1)$ for $|t|<1$, where $u$ now denotes the bit of corner 6. Home 1 reads its magnitude in the word from home 3. This is a supplied preparation. Measure entropy in bits. With $p_t$ the answer probabilities and a dot denoting the derivative at zero, normalization gives

$$
\dot H=-\sum_y\dot p(y)\log_2 p_0(y).
$$

For the joint answer the slope vanishes because its reference weights agree. At the centre $-\log_2 p_0(Y)=9-j$. Each of the two pairs meeting corner 6 ties with probability $1/4$ if $u=0$ and zero otherwise. The remaining pair ties with probability $1/8$ in either case. Thus the conditional means of $j$ are $5/8$ and $1/8$. The measured slope is $(5/8-1/8)/2=1/4$ bit per unit of $t$. As a control use the positive sign on that same word in place of the corner bit. Reversing both exterior signs at that neighbour exchanges the sign classes and preserves $j$, giving zero slope. The [replay](patch_clock.py) counts both slopes directly from answer frequencies.

There is also an exact check beyond the derivative. Write $h$ for binary entropy. Under the corner bias the conditional alternatives inside each tie remain equally likely. The joint entropy is $8+h((1+t)/2)$. Subtracting the mean number of lost signs gives

$$
H(Y)=8+h((1+t)/2)-3/8+t/4.
$$

The entire linear term comes from the information lost at the centre. Restoring the signs gives the joint entropy again. No stress calibration or proper area measurement enters this variation.

## Which clock could move?

On the support of the joint table, the diagonal density is a multiple of the identity. Even extending this diagonal density to act on all matrices on that support leaves every matrix fixed under the [modular action](../../../extra/machine_checked_finite_event_algebras.tex#L1176-L1183) $\rho^{it}B\rho^{-it}$. At home zero the diagonal density for $Y$ has unequal entries. Every function of the written answers still commutes with it. An operator connecting two unequal weights would acquire a relative phase. No comparison in this experiment implements that operator.

This excludes a clock inferred solely from these protected records and their diagonal table. It leaves the [two changing local projections](PHASES.md) intact. A different field algebra or state needs its own preparation and a measurable comparison that changes under its flow. A bias of the answers alone cannot establish that comparison. These tests leave the regional source premise open.

## Replay

The [calculation](patch_clock.py) obtains the affine map from the all-positive choice of one orientation per side and its thirty single flips. Binary elimination retains one opening per joint answer at the stated centre and a basis for invisible changes. In each class run two representatives differing by the first invisible change. Settle the whole sphere with root zero. Check all words in both groups against an exact rational replay. Only the second sends need rounding, with error at most $2^{-97}$. The comparison of 48-bit bins uses the exact replies. The SHA-256 takes the opening mask in lowercase hexadecimal, a space, the [96-bit execution digest](README.md#replay) and a newline for each representative in replay order.

~~~sh
python -m model.candidate_laws.hinge_votes.patch_clock
python -m pytest -q model/candidate_laws/hinge_votes/test_patch_clock.py
~~~

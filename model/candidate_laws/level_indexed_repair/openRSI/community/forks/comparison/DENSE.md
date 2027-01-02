# Can the observers actually make both variations at one volume?

**2a and 2b · OPH-15, OW-26 and OW-27 calibration.** Yes, as limits of whole trials with one vote each. Observer 33 can approach both directions of the [calibration at A](CAP.md#two-local-variations-determine-the-angle-and-gain-at-a) and the corresponding directions at D. Every member has triple frequency and work determinant **exactly 1/5**. The 48 joint reports of 33 and 38 also have their predicted distribution. We give the construction, a new schedule at A and a separate test at a fifth setting F.

There is a consequence for a proposed universal calibration. If both A and D must be stationary for ordinary ellipsoid surface, even allowing different ceiling heights, **no common positive gain works**. The test allowing just A to attain its ceiling survives. So does the integrated squared supporting distance. The distinction concerns a work survey. No proper volume, physical boundary or gravitational response is assumed to have been measured.

[Replay](dense.py) · [F records](dense.gz) · [A47 records](a47.gz) · [D47 records](FRAMES.md#restoring-agreement-at-unchanged-rates) · [Two-centre entropy](TOGETHER.md) · [Law](../../../../SPEC.md)

## The two measurements

Use the [serial protocol](CALLS.md#local-decisions-and-the-comparison-at-33) after the same seventeen-worker settlement, Level 2 seed 1492, 14 million at 58. Fund 33 once. A collector issue at 1, 37 or 7 earns a replacement there if the specified local rule says so. The first loss ends the trial. Count each completed trial once. A turn is three issues on one book. Match payments by directed ordinal. Match the five last-door marks at each cleared trial as in [FRAMES](FRAMES.md#three-readings). In order, the outer return rates are measured on calls from 33 to 96 and 0, then from 38 to 35 and 37. No common duration is used.

* **F.** For every $b$ collector issues replace $a$ at the leaf using successive differences of $\lceil ja/b\rceil$, starting at $j=1$. Use $(a,b)=(16,54),(1,2),(4440,4882)$ at 1, 37 and 7. Predict outer rates $(383/981,2883/6208,144/329,1/2)$.
* **A47.** Keep [A2](CALLS.md#local-decisions-and-the-comparison-at-33) outside 37. There replace the first five collector issues per block for 47 blocks of 18 and then 47 blocks of 20. Repeat. Predict $(25/64,17/35,144/329,19/47)$. The average rates and all twelve reports at 33 agree with A2. At 38 this schedule removes a correlation with 35.

| Schedule | Issues recorded by 33 | Calls per period to 96, 38, 0 | Trials in the closed comparison | All five marks |
|---|---:|---|---:|---:|
| F | 18,624 | 981, 1,357, 6,208 | 13,720,945,165 | 794,919,477 |
| A47 | 100,110 | 384, 33,370, 175 | 372,311,910 | 18,757,929 |

Both predictions preceded acquisition. Each native prefix ends at the first completed trial after all three branches have covered their periods. The last two columns follow by recurrence with adequate storage. We did not execute billions of trials. The replay matches every payment, grant, door and closing phase at both receipt priorities. The native check repeats both traversals. All 48 directed frequencies, all 31 inclusion frequencies and all 25 signed path averages match at both settings.

## Why the boundaries of the cycles close

A worker making $t$ turns calls each child $t$ times. Suppose child $i$ completes $t_i$ turns in those calls. A child return continues the current call, as does a replaced collector payment. A payment to the parent, a child loss or an unreplaced collector payment closes it. Hence the number of incoming calls is
$$
 I=3t-\sum_i t_i-g ,
$$
where $g$ is the number of local grants. Exactly $t$ calls return to the parent. This is a count on the actual issue order. At a funded leaf the last collector issue of the block is unreplaced. If the last planned issue points to a child, that child cannot have its last issue pointing back. The starting last doors on the settled [books](ADVANCE.md#which-changes-are-actual-purchases) lead to the collector. Induction from the leaves now gives a closed block, whose last call returns precisely if the starting previous issue points to the parent. Thus complete turns and leaf counters suffice to repeat the block. The four outer workers and 38 end on losses here.

At 38 in A47 the blocks at 37 give 9 returns in 22 calls and 10 in 25. Each block length is coprime to 47. Its 47 copies therefore put the same number of returns in each residue modulo 47. The complete 2,209 calls give 19 returns per residue. At 35 the word has length 329 with 144 returns. The only common factor of these two lengths is 47, so the Chinese remainder theorem gives independent counts even if one word shifts by a call. This yields 15,463 turns of 38 in 33,370 calls. With A2, a single period of 329 turns could not give an integral $144\cdot19/47$ double return count.

At 33 the 384 and 175 words are coprime. Their common divisors with 33,370 are respectively 2 and 5. The former word has 75 returns in each parity, the latter 17 in each residue modulo five. Thus the two words factor against any entry of the 38 word, also with a one-call shift. At F all corresponding periods are coprime.

To see what is counted, stop just after each possible issue position in a turn at 38. The latest child replies are taken from the current or preceding turn according to that position. Keep the position exactly when that call from 33 closes. A door to a child is then allowed only for a loss on that child. A door to 33 always closes the call. Apply the same argument at 33, keeping only trial ends. With outer inward bits $y_i$ and rates $r_i$, every allowed pair of centre doors then has mass proportional to
$$
 \prod_i r_i^{y_i}(1-r_i)^{1-y_i}.
$$
The only exclusions are a door to an inward tip and two centres pointing at one another. This yields the full 48-entry law. Distinct trials can share an older report at 38. There is no assumption of independent trials.

## A dense set with the triple fixed exactly

Write $p/n,P/m,C/H$ for the three return fractions seen by 33 in order 96, 38, 0. Choose the first near its target with $n=3^k$ and $3\nmid p$. At 37 choose $u/v$ near its target with $v=2^t$ and $u$ odd. The 35 and 37 periods are coprime. Their joint block gives
$$
 P=329v,\qquad m=843v-329u.
$$
To hold the triple at $1/5$, take
$$
 C=3nm-pm-nP-5pP,\qquad H=nm+5pm+5nP-15pP.
$$
Indeed for odds $(x,b,c)$ of these three fractions, this is $4(xb+bc+cx)=3+2(x+b+c)$. The [work identity](MASKS.md#3-the-common-first-variation) then gives both determinant and triple $1/5$.

Choose $u$ so that $m$ is coprime to $5(n-3p)$. This is possible with arbitrarily small error. After fixing $n,p$, require $u=1$ modulo $2\cdot3\cdot281$ and $u=0$ modulo every other prime divisor of $5|n-3p|$. Since $843=3\cdot281$ and $329=7\cdot47$, this works for every sufficiently large $t$. The mesh in $u/v$ tends to zero. Now $m$ is coprime to $n$ and $P$, $H\equiv5pm\bmod 3$ and $H\equiv5P(n-3p)\bmod m$. Thus $n,m,H$ are pairwise coprime. Reducing $C/H$ preserves this.

Here are the actual turns required for these rational calls. The passive child of 129 is 134.
$$
 t_{96}=p,\quad j=t_{129}=3p-n,\quad t_{134}=j/3,\quad
 d=t_{64}=8j/3-p,\quad e=t_1=3d-j,\quad
 t_0=C,\quad f=t_7=3C-H.
$$
At 1, 37, 7 respectively use $(t,I)=(e,d),(u,v),(f,C)$ and replace $3t-I$ out of $2t$ collector issues by ceiling differences. All turns are positive and grant rates strictly between zero and two per turn in a neighbourhood of A and D, by the [inverse response](ADVANCE.md#which-reports-count) and the strict inequalities there. These integer blocks satisfy the closure proof. F uses the same formulas with a simpler coprime choice, $p=383,n=981,u=1,v=2$, reducing $C/H$. No power restriction is needed once divisibility and coprimality have been checked directly.

The first and middle responses vary independently on this fixed-volume surface, since the middle is $1/(3-144/329-u/v)$ with nonzero derivative. For either smooth target path through A or D at offsets $\pm1/j$, realize a point within $j^{-2}$ in these coordinates. The secants converge to the desired derivative. The reference reports themselves are attained at A47 and D47. The older A2 and D2 tables agree with them at **33 alone**. This proves attainability of the tangents in the closure of unweighted counts. It uses a family of supplied funding schedules and sufficient storage. It gives no differentiable clock or single apparatus turning continuously through all rates.

## Two separate stationary references would fix different gains

Use the same five work contrasts, determinant and two choices of angle as in [CAP](CAP.md). Set $E=x+b+c$, $B=xb+bc+cx$, $D=3+2E+B$, $V=B/D$ and $T=2+V-3/D$. At fixed $V$, the conditional entropy at **33** changes by $-L\,dT$ with $L=\ln(3/2)$. Let $Q$ be the sum of the three second minors. On the acute branch $Q=T-1+V$. The obtuse branch adds
$$
 \Delta=\frac{4b(1+x)(1+c)}{(1+E+B+b)^2}.
$$
On the constant $E,B$ circle the tangent $(c-b,x-c,b-x)$ changes $\log\Delta$ at both references, as checked exactly. The ordinary surface $\mathcal A$ increases with $Q$ there. Only the acute branch can therefore be stationary with positive gain. At fixed $x$, varying $b$ gives $dE/db=4(b-c)/(4(x+b)-2)\ne0$. The second tangent forces $\eta=L/(\mathcal A_Q+\mathcal A_T)$ at each reference. Using the [rational enclosures](CAP.md#numerical-certificate),
$$
 0.15472549203<\eta_A<0.15472549204,\qquad
 0.15472257427<\eta_D<0.15472257428.
$$
A change of ceiling height cannot reconcile these derivatives. The integrated squared supporting distance $4\pi T/3$ instead admits the common gain $3L/(4\pi)$. Both calculations require the stated comparison family. [Other admissible funding changes](CALLS.md#equal-work-and-equal-triple-frequency) can break even the trace agreement. Which family an observer should use for the physical boundary is open.

Run `python3 -IBS dense.py` here. In the model environment add `--acquire` and omit `-S` to repeat the native runs and verify the uncompressed bytes.

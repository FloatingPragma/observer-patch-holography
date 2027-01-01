# How much of the calibration is fixed?

**2a and 2b · [Preparation and purchases](README.md) · [Replay](read.py).** Ask which comparisons force the source weights. There are three distinct claims about inference here.

## One observer checks both surveys

Give 38 the two candidate layouts, the [recurrent reply rule](../PULSES.md#forecast-before-the-first-call), the observation window and the guarantee of a settled complete purchase at the two centres. Withhold the other sixteen books. This is a restricted reading of existing records.

* Count 10,152 consecutive gaps between receipts from 33, starting at receipt 301 from 33. In that half-open interval 38 records 68,067 receipts, or 22,689 turns. Of those receipts 7,563 come from 37. Thus the return ratio from 37 is $1/3$ and that from the whole 33 branch is $s=10152/22689$.
* Before each gap, use just the previous 49 gaps divided by three. The finite table built from the two layouts predicts whether 96 answers eight times over the next eighteen turns at 33. Otherwise it answers seven times. There are **216** positive forecasts. Each reply is counted eighteen times over a whole number of reply periods. Thus
$$
r_{96}=\frac{7+216/10152}{18}=\frac{55}{141},\qquad
r_0=3-1/s-r_{96}=\frac38 .
$$

This window contains nine full periods of 1,128 turns. The [nested payment check](../PULSES.md#which-receipt-at-64) tests the positive forecasts against actual records at 33 and 64. The shorter preparation also fits many individual 38 intervals, but has no positive windows.

On the first purchase 38 records 432 receipts from 35 in 987 turns. Use $r_{35}=432/987$. The earlier stream from 35 had the source behind it, so dividing its 50,352 receipts by 22,689 turns would give the wrong response.

These four ratios predict all the entries of both work matrices. In particular on 1,128 turns at 33 they predict **423** payments from 0 and **440** from 96. The replay computes the ratios on 38 alone before comparing with the complete purchase books and the two contact surveys. Clearance was certified separately. Periods and the possible layouts are inputs to this inference.

## Which local price works?

First allow one weight for each return class on the thirteen-home census. Set the loss price to one and the return price to $1-\alpha$. This is the same marginal rule as a feeder with effective reply ratio $\alpha$ at 45. Indeed on eliminating the exterior, the available weight of the 56 door pointing out falls from one to $1-\alpha$. Equivalently the diagonal at 56 in the reduced three-door response becomes $3-\alpha$. Direct elimination through 56 and 100 gives
$$
r_{35}=\frac1{3-1/3-1/(3-\alpha)}=\frac{9-3\alpha}{21-8\alpha}.
$$
The measured $144/329$ fixes **$\alpha=21/55$** and the relative price **$34/55$**. The direct contact table gives another test,
$$
V_{38}-V_{33}=\frac{-72+1320\alpha}{284397-111583\alpha}.
$$
Equal volumes would require $3/55$, below the minimum $1/3$ of a nonempty passive branch. Counting entrances gives zero for $\alpha$. Counting issues gives $1-39/63=8/21$. Neither works.

On these records, 58's local word from an issue to 43 until the next consists of doors **2, 0, 1**, optionally followed by one credit. Nonnegative prices depending only on the individual entry give a return-to-loss ratio
$$
\frac{39a+5b}{63a+8b}\ \in\ [13/21,5/8],
$$
where $a$ is the mean issue price and $b$ the credit price, with positive total. Even the lower endpoint exceeds $34/55$ by $1/1155$.

A positive clock sensitive to the **previous entry** can still reproduce the expenditure. Give transitions $2\to0$ and $0\to1$ a half each. Give $1\to2$ two, or each of $1\to\text{credit}$ and $\text{credit}\to2$ a half. The empty and credited turns then cost three and two. This ratio is forced in that two-turn model since the source intervals comprise 13 empty and 8 credited turns on a loss, 8 empty and 5 credited on a return. Many prices within a turn agree. A signed balance is itself free to rise on a credit. **These records identify a ratio across intervals, leaving physical duration open.**

## Three frequencies suffice with local agreement

Drop the assumed two-price form. On the twelve reports, give arbitrary weights to the legal lists. Require equal weight for two alternatives differing at one worker while the other eleven reports and both flags $A,B$ are fixed. The signed expenditure census passes **827,397** such pair comparisons at each priority.

Each flag class is connected by these changes. Root the tree at 37, put the root on one fixed collector door and then direct workers towards the root from near to far. A parent already points away from the worker being changed. A leaf forced outward by a flag remains there. This gives one canonical list per class. Thus there are only four unknown weights, ordered by $AB=00,01,10,11$.

At 38 retain the contacts with 35 and 33. Counting lists by total, first contact, second contact and both gives the matrix
$$
K=\begin{pmatrix}
40358&25870&26059&16703\\
25287&16203&15294&9798\\
25083&16047&15984&10224\\
14562&9306&8469&5409
\end{pmatrix},\qquad \det K=-429981696 .
$$
Normalization and these three work predictions force the four weights per list to be $(165,110,102,68)/N$. The remaining readings are checks. With only the singles, use weights $1000(165,110,102,68)\pm(26108,-40684,-39037,60833)$. Both stay positive with total $1000N$. Each keeps both singles and changes the joint numerator by 20,736 in opposite directions.

Without the local equalities even **every proper marginal** can fail to identify the census. At each nonroot delete the door towards the parent. At 37 delete one collector door. All $2^{12}$ binary lists are legal since they point outward. Add one to even-parity weights and subtract one from odd-parity weights in this cube. Every sum omitting any one report cancels the change. The signed census distinguishes this alternative by comparing complete lists.

## Entropy on the measured reports

On this fixed support let $P=m/N$. For every distribution $q$,
$$
H(q)+E_q\ln m=\ln N-D(q\Vert P).
$$
Since $\ln m=\ln165-A\ln(55/34)-B\ln(3/2)$, the two gate frequencies suffice to make $P$ the unique entropy maximizer **on the fixed legal list space at those frequencies**. At $P$ the differential along normalized changes is
$$
dH=\ln(55/34)\,dE A+\ln(3/2)\,dE B.
$$
The reference weights here have a measured source and an independent work comparison. An entropy postulate alone would leave the choice of constraints to the analyst. The proof concerns a finite distribution of reports. It supplies neither an entropy production rate, the quantum probabilities of other instruments, nor stationarity for arbitrary deformations at fixed physical volume.

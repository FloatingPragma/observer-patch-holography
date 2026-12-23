# Same settled votes, different elapsed exposures

The [two-pass experiment](STOPPING.md) tests a difference between two repairs that cannot be observed in either released book by itself. Each column moves when its own vote crosses a contact. No external count chooses the end of the sequence. The mechanism also supplies a check on what the [one-book entropy minimum](../return_vote/A3.md) leaves undetermined. The final law remains open.

## 1 · Substrate

Each pass uses the conjugate actuator of [Return Chord](BRIDGE.md). The calibration distinguishes every signed port and reads the correct incoming and outgoing polarities. Therefore the [projected crossing proof](../return_vote/A3.md) applies to each provisional trial. Write $U$ for the five-word law there. At a positive return the five transported signs at one contact are equal exactly when each sign at its source agrees with the preceding transported sign. This is because all the intermediate transports are invertible and the circuit closes. Agreement is equivalent to an absolute total of five. The [exhaustive check](test_stopping.py) also verifies this at every binary input, including a reversed return.

The two stopping rules have probabilities $a=41/81$ and $a=41/1296$ of success. With fresh independent proposals their successful votes have the **same** law $U$. For any full accepted list $r$ the probability of acceptance on attempt $n$ and of that list is
$$
 (1-a)^{n-1}a\,U(r).
$$
Hence $N$ is independent of the successful list and of the earlier preparation. Rejections need no permanent public record. The column is retained while they occur. This independence would fail for a repair which reused the old questions during retries. The vote carries the column around five contacts on every attempt, even a reversed return. No additional pulse occurs on selection, alignment or publication.

## 2a · Observer measurements

Let $B$ be the first five-word book at a corner. It fixes a drive and two polarizers through the named home's [received words](PLAN.md). After $n$ returns let $K_n(y\mid B)$ give the signed command from the two sign comparisons and a fresh fair choice of alias. The [complex calculation](BRIDGE.md) gives the same probabilities. Denote the mixture over $N$ by $K_a$. The second successful ring, conditional on its target word, has the usual conditional law of $U$. The [alignment](../return_probe/RELEASE.md) maps that fibre bijectively and with equal weights onto the fibre of the new word $y$. This is precisely where independence of the successful ring and the retained memory is needed.

Therefore if the second public book $R$ has target $y$,
$$
 J_a(B,R)= U(B)K_a(y\mid B)\,U(R\mid y)
         = 24\,U(B)U(R)K_a(y\mid B).
$$
In this formula $U$ assigns probability $1/24$ to each signed target. The two polarizers, drive, column motion and answer probabilities all transform under the same proper turns. The first list distribution is invariant under those turns and the alias is fair. Thus averaging $K_a$ over $B$ gives exactly $1/24$. Both marginals of $J_a$ are $U$. Independent corners and unchanged hexagons give this conclusion for each whole book. Copies agree and the address masks are fixed. A single-pass observer given the complete deliveries of either pass has no test of which rule was used. This is a statement about the declared public records. Changing the release to report rejection counts or public arrival delays could break it.

### Reading a distribution of pulse counts

Use the frame with the drive along port 0. For a prepared matrix entry $z$ in the eigenbasis of the drive, the off-diagonal entry after one return is $e^{-i\theta}z$, where $\theta$ is the signed eigenvalue difference times five exposures. Summing over the geometric count multiplies that entry by
$$
 \gamma=\sum_{n\ge1}a(1-a)^{n-1}e^{-in\theta}
       =\frac{a}{a+\exp(i\theta)-1}.
$$
The three distinct positive gaps are known from the actuator. No success rate enters the memory circuit. A [separate test](test_stopping.py) evaluates the geometric series by a real matrix inverse on the twelve port contrasts. That calculation checks the prediction and is never used to generate a trajectory.

For an answer at direction $x$, the random matrix
$$
 A(x)=2I-5xx^T+i C_x
$$
has expectation equal to the output matrix. This follows by the second and fourth moments of the ports. Let $A_j$ be the corresponding entry in the same drive basis in trial $j$. For any common count distribution independent of the input the estimator
$$
 \hat\gamma=\frac{\sum_j \overline{z_j} A_j}{\sum_j|z_j|^2}
$$
is conditionally unbiased given the preparations. The twelve possible values give a range width $d_j$ for either real coordinate of the numerator term. For that coordinate a half width of $\sqrt{\log(48/0.01)\sum_j d_j^2/2}/\sum_j |z_j|^2$ follows by Hoeffding. The sum of the 24 error allowances is 0.01. This bound uses independent trials within an arm. The two stopping rules on the same booking need not be independent.

## 2b · Shared events

Let $r$ be the radius of the disk enclosing both coordinate intervals. Under the common count hypothesis,
$$
 \mathbb E[N]\ge \frac{\max(0,|1-\hat\gamma|-r)}{|\theta|}.
$$
Indeed $|1-e^{-in\theta}|\le n|\theta|$. A disk excluding the unit circle also rules out a single fixed count for the entire panel. Under the additional hypothesis of geometric stopping, $(1/\gamma-1)/(\exp(i\theta)-1)$ gives the mean directly. For $r<|\hat\gamma|$ the error after substituting $\hat\gamma$ is at most
$$
 \frac{r}{|\exp(i\theta)-1|\,|\hat\gamma|(|\hat\gamma|-r)}.
$$
A disk containing zero gives no such inverse bound. The measured quantity counts the exposures experienced by the moving column. The observer has no separate measurement of an idle wait. Three complex moments do not specify an arbitrary distribution.

## What this says about A3

For a conditional comparison, take the following independent reference at one pentagon.

1. Choose two independent provisional rings by the projected disk rule and require local certification of both. Keep a blank for both if either fails.
2. Given the first ring, use a separate sequence of projected trials with the specified stopping criterion. Carry its column on every passage. Read the direction using independent projected disks at a uniformly proposed port, repeating the two agreements until success. Give it a fair alias. These disks and the live two-ball competitions have the same sign law by the projected area argument.
3. Keep the two provisional rings only when the second target equals that signed answer. Otherwise put blanks at both rings. No alignment is used by this reference.

The probability of retention is $(41/1296)^2/24$ independent of the first accepted list. The conditional two-ring law is exactly $J_a$. For hexagons use independent ordinary certifications on the two passes. Make all corners independent in this reference. On every fixed restriction of the paired journals a feasible outcome requires retention at each visible corner. Thus the reference mass there is the live mass times the product of those retention probabilities. The [weighted divergence calculation](../return_vote/A3.md) proves the unique minimum for feasible complete journals with positive restriction weights and a complete joint view. The choices of visible addresses must be fixed in advance. The claim concerns the committed two-pass records. Its reference still uses a stopping criterion, crossing measure and memory. It does not derive their physical selection.

There is a strict counterexample to inferring this minimum from the two separate settled laws. Use both complete individual books and their joint view with arbitrary positive weights, but take the independent product reference on the joint book. At a corner, on the positive-probability subset $u=v=p$ the prepared ray is fixed by the drive. The target direction has probabilities $(1+p\cdot x)^2/16$. Exactly one direction is forbidden. Giving the other eleven equal probabilities and keeping both aliases fair preserves support. Use this change at every rotated copy of that subset and keep the original conditional release of neighbours. Rotation invariance preserves the uniform target marginal and hence both complete book marginals. The separate costs stay fixed. The joint divergence decreases strictly since the conditional distribution is now closer to uniform on its support. Thus a reference that ignores the memory fails even if the two books separately pass every distributional check.

# Can a fixed receiver weigh work from the repairs?

The return prediction is conditional on the [Joint instrument](../README.md), including its Born probabilities and measurement updates.

**Home 5 read the spendable amount in all eleven preparations.** It used just the number of returns to one slot at each stop. The source had no spare reserve at the start. Each cancellation made two halves available and left two halves on a contact. Reversing the signs leaves this balance unchanged.

[Plan](PLAN.md) · [Repair and instrument](run.py) · [Reader](read.py) · [Reports](returns.gz) · [Checks](test_release.py)

The law is [Duet Joint](../README.md) at level 0. The final law remains open. This test connects an actual release, a frequency and a withdrawal on the same law. It measures the work a packet can deliver. A separate mass for either of the cancelling signs remains undetermined.

## 1 · Substrate

Give every home the minimum six halves, every edge zero writing and all hands the prescribed opening turns. Use a randomized matching with zero to ten disjoint vacancy and double pairs. Singles fill the remaining homes. Run the strict comparisons through all retries. A successful repair replaces two load deviations by one unit writing, so that each endpoint receives one spare half. Every pentagon has at most two of these disjoint writings. No positive face remains.

Offer all spare halves toward home 5 along a fixed contact tree. Each child stops at its first empty reserve after all its children finish. Home 5 counts the accepted offers to a neighbour through the first refusal and takes back the successful payments. This count sets the debit. It stays outside the reader. Each home now has six halves and zero or one incident unit of squared writing.

The opening load work was four halves per pair. The two halves left on its contact are inaccessible to these offers. In particular a payment tells how much can be withdrawn after collection. It need not give the total cost of the preparation. Compare the distinction between [reserve offers and signed currents in ordinary Duet](../../../openwave/echo/PAYMENT.md).

## 2a · Observer measurements and effective fields

### A counter independent of the payment

Use the same preparation and inverse at every stop. Split one amplitude from the even slot of 5 along the tree into equal amplitudes at all homes. At each home turn the even slot to

$$
g=(1/\sqrt6,1/\sqrt6,1/\sqrt6,1/\sqrt2,0).
$$

Call the resulting uniform vector $G$. On collection undo the turns and tree. The fraction in the original slot estimates $|\langle G,U^n G\rangle|^2$. The instrument depends on the contact list alone. Only the intervening Joint exchange uses the local prices and the paid reflection. The stop $n$ counts exchanges. No duration is assumed.

### Why the lowest beat is visible

Use $V,S,A,P,t,f$ from the [two deposit calculation](../gap/README.md), so $A=2(I-V^*SV)$ and $t=(w/64)^2$. Write $p_+=\exp((\sqrt5-3)/32)$, $p_-=p_+e^{-1/64}$ and $T=(20/64)^2$. Only the bounds $p_-\le p_i\le p_+$ and $0\le t\le T$ enter the estimate. No pair count or source address enters.

The unpaid matrix $A_0=\sqrt P L\sqrt P$ has zero mode $f$. Its second eigenvalue is at least $p_-^2(1-\sqrt5/3)$. Indeed each conductance is at least $p_-/3$. Exchange the factors of $\sqrt P L\sqrt P$ to get the same nonzero spectrum as $\sqrt L P\sqrt L\ge p_- L$ and use the [graph gap](../../duet_cycle/DRAIN.md). Adding $tP^2$ raises every ordered eigenvalue by between $tp_-^2$ and $tp_+^2$. In particular the lowest angle $\omega$ lies in $[0,\pi/2]$ and

$$
tp_-^2\le4\sin^2(\omega/2)\le tp_+^2.
$$

Put $d=T(p_+^2-p_-^2)$ and $a=p_-^2(1-\sqrt5/3)-d>0$. The residual of $f$ about its mean has norm at most $d/2$ by the variance bound for a variable in a range of width $d$. Every higher eigenvalue exceeds the mean by at least $a$. Hence the norm of the component outside the lowest eigenvector $u$ is at most $d/(2a)$. Choose the sign of $u$ for positive overlap. Then $\|u-f\|\le d/(\sqrt2 a)$.

Let $\Pi=(I+S)/2$. Since $SG=G$, the projected vector $\Pi V f$ can be compared directly with $G$. Its odd entries vanish. Its contact entries at the two ends of each edge already agree because $f_i\sqrt{A_{ij}}=\sqrt{q_{ij}/(3Z)}$. Write $r=\sqrt{p_+/p_-}$. After multiplication by $\sqrt{20}$ the norm of the three equal contact entries lies in $[p_-/(\sqrt2 r),p_+r/\sqrt2]$. The even entry lies in

$$
[\sqrt{1-p_+^2/2-Tp_+^2/4}/r,\quad r\sqrt{1-p_-^2/2}].
$$

For each interval take the greater endpoint distance from $1/\sqrt2$ and let $b$ be the Euclidean norm of these two distances. Thus $\|\Pi V u-G\|\le b+d/(\sqrt2 a)$. The squared norm of $\Pi V u$ is $1-\sin^2(\omega/2)$. After normalization its weight outside $G$ is at most

$$
e=\frac{(b+d/(\sqrt2 a))^2}{1-Tp_+^2/4}.
$$

Within the span of $Vu$ and $SVu$ the exchange rotates by $\omega$. The normalized vector along $\Pi Vu$ is even under $S$ and has return amplitude $\cos(n\omega)$. This also holds at zero, where it stays fixed. All other components of $G$ are in orthogonal invariant spaces since $G$ is even. Their total weight is at most $e$. The return amplitude differs from $\cos(n\omega)$ by at most $2e$, so the return probability differs from its square by at most $4e$. The [interval calculation](read.py) gives $4e<0.01218$. Use the registered 0.016 allowance at every stop.

## 2b · Shared readings

At each of 44 stops the receiver counts 16,384 releases. Take exact binomial intervals with tail $0.01/2000$ on each side, expand by 0.016 and intersect every compatible angular branch. Across 484 counts coverage is at least 99% under the stated sampling. If the surviving angles have endpoints $l,h$, the continuous interval for the number of halves is

$$
[128\sin(l/2)/p_+,\quad128\sin(h/2)/p_-].
$$

No evenness constraint enters. The largest width is below 0.32 halves. Each interval contains one integer. In shuffled order the predicted counts are 2, 6, 10, 12, 16, 18, 0, 20, 4, 14 and 8. On a separate collection after 23 exchanges the actual recipient offers to a neighbour until the first empty reserve. Each count agrees with the prediction. Home 5 receives all reports by neighbour exchange. The audit checks the withheld source receipts last.

A separate calculation on the twenty projected entries checks the entire distribution of returns. For each eigenvector $u_j$ of $V^*SV$ with eigenvalue $d_j$, its even direction has weight $2|\langle G,Vu_j\rangle|^2/(1+d_j)$. The even remainder perpendicular to all local directions has eigenvalue $-1$ under $U$. Sum the weighted cosines and the remainder before squaring. All 484 probabilities fall inside the binomial intervals even before the allowance.

**Why this still leaves an individual mass open.** Reversing every sign flips the written edges but preserves all squared writings, the released amount and the calibrated upper sector. Thus the same launch gives the same return probabilities. The [charge offset in an additive inventory](../../../openwave/radar/PARTITION.md) changes the two opening shares in opposite directions and leaves the pair total unchanged. The added paid experiment begins after cancellation and reads no separate share. Assigning half the total to each sign would require a further premise. The experiment also supplies no independent recoil, proper time or identification of an electron.

## Replay

The OPH Python extension ran from the [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72). Each full exchange distribution runs once per setting. The terminal checks cover all twenty possible credits. The archive retains all slot counts and a digest over ordered one-byte indices per stop. Each home receives the same books. The uncompressed SHA-256 on Windows and Linux is 803a2c6bd5154551fddd44ce0e8ed5ac00ad550b6bcb3fe735a044e9b50c6e1d.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_joint.release.run 3
python -B -m model.candidate_laws.duet.experiments.duet_joint.release.read
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_joint/release
~~~

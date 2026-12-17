# Independent reports from admitted polar signs

**2a · Result.** A reader using the last three admitted signs gives the
right frequency and the wrong two-round entropy slope. Pooling disjoint
signs gives independent reports. The cost is two or three guarded
primaries per block asymptotically, with different regional answers.
The extra trials needed for exact independence are counted below.

## What the observers compare

Use [the registered six homes](../sky/METRIC.md) at World fork 204,
Level 202 shot 0. The [receipt](result.json) binds the manifest and the
111-home extract. These are prepared follow-ups on the [transported
polar ensemble](../skystress/TRANSPORT.md), on fresh independent copies.
Use one fixed ensemble throughout a bank.

* On each guarded primary, the incoming AC total is a Bernoulli flag with
  probability $q$. Subsequent sign settings use no knowledge of $q$.
  When AC is present, measure the Z sign with conditional mean $r$.
  Thus the sequence of admitted signs is iid and independent of the
  sequence of opportunities. A withheld move using the launch flag
  changes $r$ from $3/4$ to $7/8$ at the centre. The decoder never sees
  that launch flag, $q$ or $r$.
* Keep the sharp primary letter within its arm. Its conditional split
  is fair. Use the recorded endpoint to prepare the chosen input pole
  independently of that letter. Add one fresh independent fair answer
  per primary. For example, on the [prepared transmitter](../sky/report.py)
  clear C by parking, use one isolated UC visit, read the position, then
  restore U by a swap if needed. The reader requires independence of
  these answers from admission and sign. An arbitrary unreset launch
  has no such guarantee.
* Receiver R = 1600534550 gets only the decoded message at its ordered
  UR visits. U = 1600534729. [Readiness and parking](../skycontrol/README.md)
  are supplied first. Readiness succeeds with probability 0.9995831155
  per attempt, independently of the sign bank. Keep readiness failures
  separately. Private comparison, sign storage, coins, retries, copy
  access, resets, no timing side channel and collection of the answers
  at the sender are apparatus. No clock synchronization is inferred.

## The flag

Let $a=23/64$. On a BD selector show the blank with probability $a$.
On an AC selector, give it probability $55/64$ when three admitted
signs agree and $37/192$ otherwise. The chance of agreement is
$(1+3r^2)/4$, giving
$$
 T=a+qr^2/2 .
$$
These coefficients are fixed by the [reference detector](../sky/STATIONARITY.md).
A fixed rule using at most two iid signs cannot attain the AC polynomial
on any interval. For $p=(1+r)/2$ its degree-two Bernstein coefficients
would be $55/64,-9/64,55/64$. The mixed-sign probability cannot be
negative. Three signs suffice without access to the setting.

## Disjoint comparison

1. Collect $mN$ guarded primaries for $N$ reports, with $m=3$ or $2$.
   The first primary of each block of $m$ chooses AC or BD. Pool all
   admitted signs in order. For each AC selector draw a private uniform
   integer from 0 through 191. Below 37 show the blank, at least 165
   resolve the arm. Only on the middle 128 values compare the next
   three unused signs and blank on unanimity. For $m=2$ stop consuming
   after two if they differ. A private fair-bit source can draw eight
   bits and retry values above 191. On BD use six bits to compare with
   23. Randomness and communication have costs beyond the primary count.
2. If signs run short, continue independent primaries until filled.
   Keep each extra BD as a paid failure. Unused signs are counted.
   For a hard cap declare an explicit batch failure instead of reusing a
   sign or silently conditioning on completion.
3. Each block has $2m$ answers from its original $m$ primaries. On
   blank they are private. Otherwise send them to R. The sender uses
   one marker bit and $2m$ payload bits, padding the blank with zeros.
   R records the occupancy and return for each bit. All 65 transcripts
   at $m=3$ and all 17 at $m=2$ pass the registered transfer check.

**Proof.** Generate the iid opportunity list and an independent infinite
list of accepted signs. Attaching the signs in order has the original
joint law. A disjoint comparison leaves the unused tail independent,
also when stopping at the first disagreement. Each selector, private
coin and payload belongs to one block. With supplementation the R
reports are therefore iid. Timing, remaining supplies and shortage
reports must stay outside this R register.

With binary entropy $H$ and $B=\ln 2$, per block
$$
 S=H(T)+(1-T)2mB,\qquad C=T\,2mB .
$$
At $qr^2=9/32$, $T=1/2$. Per nominal guarded primary the derivative of
$S$ with respect to $qr^2$ is $-B$, that of the log completion count
is $B$, and their sum is stationary. This uses the larger answer set.
Retaining only the original two answers per block would divide these
two slopes by $m$. The [single-reference limitation](../skycontrol/fixed.md)
still holds. The absolute central entropy per primary changes.

## Reserve bounds

Let $X$ be consumed signs minus available signs in one nominal block.
For $z>1$ and $w=(1+r^2)/2$ the moment bound is
$\mathbb E[z^X]\le\exp(qf_m)$ where
$$
 f_3=\frac7{3z}+\frac{2z^2}3-3,\qquad
 f_2=\frac4{3z}+\frac{2z}3(1-w+wz)-2 .
$$
Indeed each nonselector contributes factor $1-q+q/z$. The selector
contributes $1-q+q/(3z)$ plus $2q/3$ times either $z^2$ or
$z(1-w+wz)$. Apply $1+y\le e^y$ to the factors. Independence in the
infinite-list construction gives batch shortage probability bounded by
$\delta=\exp(Nqf_m)$, and expected extra primaries bounded by
$\delta/[q(z-1)]$ by summing the positive integer tails and waiting
$1/q$ per missing sign. For $q\ge1/4$ this gives

| $m$ | $N$ | $z$ | Sign range | Shortage below | Mean extra below |
|---|---:|---:|---|---:|---:|
| 3 | 1024 | 6/5 | all | $2.38\,10^{-11}$ | $4.76\,10^{-10}$ |
| 2 | 1048576 | 101/100 | $\lvert r\rvert\le15/16$ | $1.61\,10^{-24}$ | $6.43\,10^{-22}$ |

At one three-primary block and $q=1/2$ the exact shortage is 1/4,
with 2/3 extra primaries on average. There is no deterministic finite
wait guarantee. A fixed cap changes the joint law by at most $\delta$
in total variation. The exact derivative above uses the nominal
denominator. With mean extra cost $e$, dividing total entropy and count
by $mN+e$ also differentiates this denominator. For $m=3$ the bound
$|\partial_q e|\le [3N/\min(q,1-q)+1/q]e$ follows by differentiating
the finite opportunity likelihood and the mean wait. Thus this correction
vanishes in the large-batch limit at interior $q$.

## Sliding control

On each AC primary instead use its sign and the last two admitted signs,
with fresh private randomization. In the stationary stream, lag-one and
lag-two blank covariances in AC order are respectively
$$
 v=(1-r^2)(1+7r^2)/36,\qquad w_2=r^2(1-r^2)/9 .
$$
For lag one, two unanimous windows require all four signs equal, and
for lag two all five. Subtract the squared unanimity probability and
multiply by $(2/3)^2$. Disjoint windows have zero covariance. In whole
primary order lag one is $k=q^2v$. At $q=1/2,r=3/4$, it is 0.015001085.
The flag pair has probabilities $1/4\pm k$ twice each. Its mutual
information $I$ is 0.001801342 nats. The entropy rate of the records
is below the marginal by at least this amount.

Along the [fixed-volume tangent](../sky/balls.py) use $x=1-q$ and
$\chi=\arcsin r$. Then $(r^2)'=3(\chi-r\cos\chi)\cos\chi/(2qr)$.
Symmetry cancels the marginal term of $I'$ at $T=1/2$, leaving
$2k'\ln((1+4k)/(1-4k))$. With independent payloads the two-record
entropy plus edge term per primary therefore has derivative
$-I'/2=\mathbf{0.00866665433}$ nats. Single-round stationarity fails
to extend even to pairs. This calculation does not give the derivative
of the infinite-stream entropy rate.

**2b · Scope.** A fixed axis measures its component. At $q=1/2$ the
translated centre and its displacement by $1/16$ along X give identical
Z data and differ by $1/1024$ in the blank probability required by
the full radius. On axis the transfer establishes a count per selected
source supply. It gives no universal rim capacity, clock calibration
or proof that controller energy belongs outside the gravitating region.

[Replay](signs.py) uses the registered transmitter and sign checks.
Counts are seeded draws of the computed probabilities. [Tests](test_signs.py)
check exact sign enumeration, reserve failures and a separate direct
two-round entropy difference. Run at the RER root.

~~~sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skytriple.signs
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skytriple
~~~

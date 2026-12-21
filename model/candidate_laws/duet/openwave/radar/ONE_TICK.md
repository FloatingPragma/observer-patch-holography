# Reading one tick from repeated payments

**Twelve joint probabilities recover a phase magnitude of 0.0625
radians per ready answer.** The logarithm of the ratio of the two
recovered readiness rates also gives 0.0625. A separate calculation
using only single insertions predicts all 81 return probabilities
after **ready, wait, ready**. The phase setting enters the forward
model. Neither inversion receives it as an input.

[Reader](one_tick.py) · [Tables and predictions](one_tick.json)
· [Work calibration](SPENDING.md)
· [Why nine coordinates suffice](MEMORY.md) · [Rule](../../SPEC.md)

## 2a · Where the clock is read

Use the [same preparation and launch via 1](MEMORY.md). After a
specified number of trips 1→5→1 require a payment from 1 to 2.
At that receipt 2 holds the only spare. Read 2's **own next questions**.
Require a specified sequence of face questions and then an immediate
successful payment 2→1 on its following question. For an empty
sequence the very next question must pay 1. A face mark R means 2
itself answered ready, even if someone else waited. W means 2
waited. Ignore all partners' answers on those faces. Require a
specified number of trips via 5 afterwards.

A probability is joint given the original launch. Count a failure
of any requirement as zero. The observers match successive payments,
and 2 reports its own intervening answers. Do not require the return
to be the next question at 1. Other homes can act freely while 2
holds the spare. No one else can transfer it. The sparse words are
selected on records of the free lottery, with no external pulse drive.

## The short inversion

Start with one trip via 5. Write $P_i(w)$ for this probability with
face word $w$ and $i=0,1$ further trips via 5. A face is proposed on
a fraction $f=75/165$ of 2's questions. The short reader obtains it
again from
$(P_0(R)+P_0(W))/P_0(\varnothing)$. An ignored face preserves
the populations, and the immediate final payment reads only those
populations. Use $F_i(w)=P_i(w)/f^{|w|}$.

Assume two distinct readiness probabilities $p,q$, a complementary
positive diagonal wait filter and a relative phase $\theta$ on
readiness. With no further trip, $x_n=F_0(R^n)$ is a positive
combination of $p^n$ and $q^n$. From $x_0$ through $x_3$ solve

$$
 x_{n+2}=(p+q)x_{n+1}-pq\,x_n .
$$

The determinant $x_0x_2-x_1^2$ is positive. The recovered rates at
price 3.5 are 0.80352257368906 and 0.85534532730742.

Now keep one further trip. For $n=0,1,2$ form

$$
 g_n=F_1(R^{n+1})+F_1(R^n W)-F_1(R^n).
$$

An ignored face minus no face cancels the two diagonal score blocks.
Only the cross terms survive. Each extra R multiplies these by
$\sqrt{pq}\exp(\pm i\theta)$. Thus

$$
 \cos\theta = \frac{g_2+pq\,g_0}{2\sqrt{pq}\,g_1}.
$$

The extra trip is essential. Without it the final trace removes
the same cross terms. With it $g_1$ is about $-2.89164\times10^{-13}$.
The 12 entries in the short table, given absolute errors of
$10^{-32}$, yield a principal angle within $10^{-12}$ of
$\log(q/p)$, taking $q>p$. The reading is insensitive to conjugation
and full turns. The relation to the log ratio uses the law's common
scale for phase and attenuation. An independent classical disturbance
of future replies could also produce a nonzero contrast.

## 1 · A second inversion and a test on three answers

Use nine possible prefixes of one through nine trips via 5 and
nine suffixes of zero through eight. Rows index suffixes and columns
index prefixes. Call the three probability tables with empty, R
and W insertions $H_0,H_R,H_W$. The
[rank calculation](MEMORY.md#1--what-an-exact-reader-needs) gives
invertible readout and preparation matrices $O,C$.

Let $X$ be the unrestricted next payment 1→2, including the sum
over preceding waits. The mandatory direct return map is
$J=(2d/165)\mathcal R$ with $d$ the upper readiness at 1 and
$\mathcal R$ the ready filter map at 2. Thus

$$
 H_0=OJXC,\qquad H_R=f\,OJ\mathcal R XC,\qquad
 H_W=f\,OJ\mathcal W XC.
$$

$J$ and $X$ are invertible. The ready amplitudes are nonzero and
the possible stays before entry contribute an invertible resolvent.
Hence $S=H_R H_0^{-1}/f$ and $V=H_W H_0^{-1}/f$ represent the two
single-answer maps in the same coordinates. The inverse is an
operation on the probability tables.

Under Duet's one-plus-two score multiplicities the positive wait
amplitudes $a,b$ satisfy $\sqrt{\mathrm{tr}(V^k)}=a^k+2b^k$.
The first two traces give the magnitude of $a-b$ and the third
selects the sign. With $p=1-a^2,\ q=1-b^2$,

$$
 \mathrm{tr}(S)=p+4q+4\sqrt{pq}\cos\theta .
$$

This again gives 0.0625 radians. With just the empty and single
tables, predict the withheld joint probabilities by
$f^3 S V S H_0$. In 512-bit interval arithmetic with input errors
of $10^{-84}$, the largest absolute discrepancy from direct
evaluation is below $1.3\times10^{-17}$.

The normalized trace $\mathrm{tr}(H_{RWR}H_0^{-1})/f^3$ offers a
separate check. It is a derived statistic and can exceed one.

| Test | Normalized trace |
|---|---:|
| Predicted from rates and angle | 1.01003621669693 |
| Direct three-answer calculation | 1.01003621669693 |
| Suppress phase on just the two inserted ready answers | 1.01365236800028 |

The prediction uses
$p^2(1-p)+4q^2(1-q)+4pq\sqrt{(1-p)(1-q)}\cos(2\theta)$.
The phase control keeps the entry, return, earlier and later trips
fixed. The two inserted filters commute. No discrimination of RWR
from RRW is claimed. The tiny raw probabilities and sensitivity of
the matrix inverse make this a finite calculation. A short series of
sampled trips would give insufficient precision.

## 2b · Scope for particles and fields

The measured clock belongs to the stationary triplet at 2.
The traveller is the reserve half. Using the same histories ties
the phase to a local answer and predicts a subsequent receipt.
It does not identify that clock with the proper time of a free
massive excitation. OW-03 still needs the independent rest energy
and a self-starting frequency-rigid reading. OW-30 still needs a
space and time dispersion relation for an identified field.
The single-filter interpretation assumes the stated instrument
class. Similarity and word prediction alone supply neither the
Born weights nor the [full reversible gauge action](../CENTRAL.md).

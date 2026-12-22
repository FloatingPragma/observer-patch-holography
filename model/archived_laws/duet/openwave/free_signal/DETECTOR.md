# A phase forecast from two local journals

**2a · At the first strict comparison of 6 and 15**, 6 records a phase
tag. Home 15 supplies its reserve before each question and its own reply,
starting with the face 4 marker and ending with this strict approval.
After correcting for those marks the mean complex score should have
angle zero before delivery and $5s/18$ radians following delivery.
Here $s$ is the opening sign at 0. These are conditional frequency
predictions. One tag cannot determine an angle.

[Detector and checks](detector.py) · [Numerical receipts](detector.json)

## Which comparisons qualify

Use an upper tag 4 hand at 6 and $(e_0+i^k e_3)/\sqrt2$ at 15. Randomize
$k$ uniformly over 0,1,2,3 independently of the offers. Either load sign
can start at 15. The two homes keep their original loads and experience
no earlier activated load operation, including holds. Face and reserve
events are allowed. On a refused question use each home's own reply,
including a ready reply when somebody else waits. A load rejected for
insufficient reserve would also preserve the formula because it skips
the turn. Any stricter selection on these journals works if it uses no
phase setting or terminal detector result.

Read the common terminal setting $b$ and let $Y=1_{\rm tag\ 0}-1_{\rm
tag\ 3}$ at 6, marginalizing both work readings and the partner tag.
Define $p_T,p_D$ as products over **all** marks at 15. At reserve $Q$
in whole units, the factors on ready are

$$r_T=\exp(-\beta Q),\qquad r_D=\exp[-\beta(Q-\gamma)].$$

Use $1-r$ on wait. Let $N$ count 15's own ready replies. The two surviving
amplitudes have squared magnitudes proportional to $p_T,p_D$. Each ready
multiplies the phase of triplet times conjugate doublet by
$\exp(i\beta\gamma)$. Wait contributes no angle.

## Forecast

The arriving hand is turned by $U_b$, the adjoint of the port 5 turn.
The opposite hand lies entirely in the doublet, so the strict sign
multiplies just the arriving doublet by $-1$ up to a common phase.
The adjoint link then supplies $\exp(-5ie/18)$ to the cross term for
incoming seam $e$ on 6–15. Summing over the noisy work measurement
multiplies it by the overlap of the two square-root response vectors.
With declared strength $\kappa$ set

$$
a=(1-\kappa)/3,\quad V=a+2\sqrt{a(a+\kappa)},\quad
H_b=-V(U_b)_{00}\overline{(U_b)_{33}}.
$$

Numerically $H_0=-0.558838-0.465153i$ and $H_1=\overline{H_0}$.
The even analyser at 6 reads twice the real part of the surviving cross
term. Hence, given the marks and setting,

$$
A=H_b\frac{2\sqrt{p_Tp_D}}{p_T+p_D}e^{i\beta\gamma N},
\qquad E[Y\mid k]=\Re(A i^{-k}e^{-5ie/18}).
$$

Before reading the terminal tags, the likelihood of any retained history
is independent of $k$. The initial relative phase never enters a readiness
probability, and there has been no earlier mixing or phase measurement of
the probes. Thus averaging over $k$ gives

$$
E[2Y i^k \overline A]=|A|^2 e^{-5ie/18}.
$$

All equalities here condition on the same history excluding $k$ and final
detector values. The score itself uses no seam or terminal bill. For an
early strict meeting $e=0$ and its mean imaginary component vanishes.
After the face 5 release $e=-s$, so multiplying by $s$ predicts
$|A|^2\sin(5/18)$ for that component. Giving every miss zero score retains
the identity after averaging over arbitrary unseen histories, with the
same zero weight for missed trials on the prediction side. This tests
the declared link response. A local response using the probe sign and
crossing work can produce the same angle.

## Direct checks

The executable uses the path 0→1→5→19→14→10 and seven half units
initially at each probe. It compares an early meeting, release on 9
with a wait at 0 blocking face 5, and both releases. The last two have
identical marks at 15, with two waits and six ready replies at prices
of seven, eight and nine halves. Test both source and probe signs and
both terminal settings. The calculation sums 225 joint detector outcomes,
checks direct native tag frequencies to $2\times10^{-12}$ and confirms
zero contrast for either single block. The no-link calculation cancels
the adjoint phase algebraically while retaining the real bills. It is
a modified detector control. The blocked release is a native control.
These selected words certify the detector formula separately from any
estimate of how frequently delivery occurs.

## Why the work explanation survives every phase comparison

The [single crossing test](../WORK_PHASE.md) extends to **every
finite native history** on the specified instrument. Let $f$ be
the change in the first participant's load, in the stored order.
When $f\ne0$ we have $f=\pm1$. Let $P$ be the sum of both prices
in whole units and $\sigma=1$ on a strict comparison, zero on an odd
move. The signed edge changes by $f$ and the load cost falls by
$2\sigma$. Hence the two participants can infer

$$
W=P_\mathrm{in}-P_\mathrm{out}+2\sigma
   =(e+f)^2-e^2,\qquad e=f(W-1)/2.
$$

They can do so before either work or phase detector is read. Here
$W$ comes from the reserve debits. The noisy three-valued **work
answer** is a different measurement. On the 48 strict receipts of
the [unrestricted runs](late.json), the formula recovers 42 blank
entries, four positive units and two negative units. For example,
trial 0 at 0–6 changes the total from 17 to 19 halves. Adding the
two units released by the load gives $W=1$, hence $e=0$.

On a move, compute the phase operator from this inferred $e$. On
a hold or a quiet comparison the link does not act. Refusals and
unfunded load contacts never reach the link. Therefore the branch
operators on every history agree exactly with the original ones if
the phase input is replaced by this function of the signed move
and bill. Induction keeps every later answer probability unchanged,
including fine phase labels and settings chosen using prior answers.
The proof keeps the classical funding and face rules, initial hands,
phase coefficient and all other operations fixed. It eliminates the
need for a **separate input to the link**. It does not supply the
classical bill itself, determine the coupling, or replace coherent
hand evolution by scalar prices.

Reversing both signs keeps $W$ while reversing $f$. An unsigned bill
alone fails that comparison. Better tag statistics on the same
instrument cannot separate the two exactly equivalent phase inputs.

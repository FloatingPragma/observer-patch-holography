# Which clock readings predict the direction of payment?

**Either stopping-count distribution at 0 determines the recipient
probabilities on this preparation.** Matching both means still permits
a directional difference. Matching either entire distribution removes
it. There is even a fixed randomized rule that reads a single question
count and produces the correct recipient frequencies across trials.
A joint record of the count and the actual recipient rejects that
rule as an account of individual payments.

[Calculation](paid_clocks.py) · [Receipt](paid_clocks.json) ·
[Launch comparison](paid_launch.py) · [Duet](../SPEC.md).
From the repository root run
`python -B -m model.candidate_laws.duet.openwave.paid_clocks`.

## 2a · The records

On L0 use single loads, blank edges and reserve 3 except for a spare
half at home 0. Supply the score-one plane $e_1,e_2$ at 0, ground
$e_0$ at 4 and 6 and upper $e_4$ elsewhere. The source may be any
pure preparation or mixture in that plane, independent of the other
homes. Use the full free lottery. Stop on the first transfer of the
half from 0. Its recipient is 1, 4 or 6 in the order used below.

Home 0 records its total questions $N$ and its ready answers $K$,
including the paying question in both. For the clock test erase the
recipient, all settings and all intermediate answers. Use only one
count $T=N$ or $T=K$ per trial. Average the following three numbers
over independent trials of the same launch,

$$
 s(T)=(.95^{T-1},.97^{T-1},.99^{T-1})^{\mathsf T}.
$$

These weights were chosen in analysis for a well-behaved inversion.
They never affect the offers. The receipt gives a calibration for
each clock. Its first column uses the equal mixture of $e_1,e_2$.
The remaining columns use plus-minus contrasts on the three
[Pauli axes](QUIET_RANK.md) of that supplied frame. Write $v$ for
the launch Bloch vector and $p$ for the recipient probabilities.
Linearity gives

$$
 \mathbb E[s(T)]=a+Dv/2,\qquad p=b+Bv/2.
$$

| Clock | Certified interval for $\det D$ |
|---|---:|
| All questions | $[-8.0373,-8.0372]\times10^{-14}$ |
| Ready ticks | $[2.1362,2.1363]\times10^{-22}$ |

Thus the same clock summary implies the same launch within this family.
To reconstruct just the direction law, put $G=BD^{-1}$ and average

$$
 f(T)=b+G\,[s(T)-a].
$$

For example, with $v=(2,-1,3)/\sqrt{14}$ the two calculations give

| Clock | First mean | Second mean | Third mean |
|---|---:|---:|---:|
| Questions | .359662039 | .483491403 | .737400899 |
| Ticks | .399042894 | .525668583 | .769147227 |

Using unrounded values each predicts
$(.366509044,.316745323,.316745633)$ for the three recipients.
The [forward sum](paid_launch.py) checks the payment calibration.
These are calculated probabilities. No sampling precision is assumed.
On the tick clock individual scores can be negative, and the largest
gain exceeds 1,000. That inversion can amplify sampling errors severely.

One simpler identity holds without inverting anything. Write
$d=e^{(\gamma-3)/16}$ for upper readiness. On each ready answer of 0
up to and including transfer, the chance to pay 1 is $d/82.5$ given
survival to that question. The setting for 0 paying 1 has weight
$2/165$ conditional on a question of 0, its own readiness is
independent of that setting and 1 always has readiness $d$. Summing
over the opportunities gives $p_1=d\,\mathbb E[K]/82.5$.

## 2b · A single-count simulation and its failing test

On the question clock all three components of $f(N)$ lie strictly
between .15 and .48 for **every positive integer** $N$. The code
checks 1 through 500 by intervals. Thereafter the absolute correction
to $b-Ga$ in each row is bounded by that row of $|G|$ times the column
of powers at exponent 500. The components sum to one exactly because
the probabilities in $b$ sum to one and each contrast in $B$ sums
to zero.

A simulator can therefore read $N$, draw an independent label with
weights $f(N)$ and reproduce the frequency of every recipient for
every allowed launch. The random draw is supplied analysis apparatus.
The same result bounds the difference between any two launches.
For three labels total variation is the largest component difference,
so

$$
 \operatorname{TV}(p,p') \le .33\operatorname{TV}(N,N').
$$

Here total variation on the right compares count distributions.
Each component of the score has range at most .33. For example a
change of $3.1758\times10^{-6}$ in $p_6-p_4$ forces the question-count
distributions to differ by more than $4.81\times10^{-6}$ in total
variation, even at matched mean counts.

**A discriminating record.** Keep the recipient at 0 and check it
against the partner's copy of the paying comparison. On $N=1$ the
simulator gives 4 probability .47482. At the actual first question
the partner readiness at 4 and 6 lies between $g=e^{-3/16}$ and
$m=e^{-2/16}$. All three paying settings have equal weight and the
same source readiness. Thus even after averaging over every prior
offer missing 0,

$$
 \Pr(4\mid N=1)\le \frac{m}{m+g+d}<.33.
$$

This comparison separates the two accounts at ordinary resolution.
The gap concerns the joint distribution. It does not imply a travel
time, a transverse mode or a flux in a calibrated geometry.

## 1 · Sum over arbitrary waiting histories

Until payment only quiet turns and ready or wait filters affect the
three triplets. The doublets stay upper, so retain only the hands at
0, 4 and 6. Use proposal weights out of 1200. Each face weighs 25.
Each edge has two load settings weighing 13 each and two reserve
directions weighing 2 each. With the maps acting backward on effects,
write $A$ for the sum missing 0, $W$ for the sum with 0 waiting and
$R$ for the unpaid sum with 0 ready. The terminal payment effects
are $b_j$ for $j=1,4,6$. All include their proposal weights.

Each passive map sums the local filters, restricting 0's reply where
necessary. On a load replace the both-ready term by the two opposed
turns with their paired signs. On a reserve offer from 0 to $j$,
move the both-ready term from $R$ to $b_j$. For each $z$ in the
table weights solve for the effect $Y$,

$$
 (1200 I-A-\lambda W-z R)Y=\sum_j b_j,\qquad
 \lambda=\begin{cases}z & T=N,\\1 & T=K.\end{cases}
$$

This gives the expectation of $z^{T-1}$ since only marks before the
paying comparison contribute a factor. At $z=1$ solve with each
$b_j$ separately for the direction law. The weighted probability of
payment on any proposal is at least $6 e^{-3.5/16}g>3$ in these units.
The sum therefore converges, payment occurs almost surely and the
inverse has norm at most $1/3$ in operator norm. Indeed the unpaid
weighted map is completely positive and sends identity to at most
$1197 I$, so the geometric series gives the bound.

### Why the determinants resolve the signal

Use the [interval turns](current.py) and the exact exponential filters.
Set $S=2^{96}$. Each real and imaginary part of a local map entry
lies within $2/S$ of the stored multiple of $1/S$. The local entries
have modulus at most one. This includes the diagonal sum of both
passive filters by Cauchy–Schwarz. Each product of up to three such
factors therefore has error below $10/S$. The absolute weights in
one system entry total less than 5000, even counting the passive
sum twice, both load corrections and the removed payment. Each
system or right-side entry thus has error below $50000/S$.

The approximate solve uses floating point with one correction.
The verifier then checks the residual using **integer arithmetic**
on the quantized arrays with the discount weights as hundredths.
It bounds every residual component by $10^{-22}$ and every complex
solution entry by 3 in modulus. Allowing for the coefficient errors,
the entrywise residual in the intended system is at most

$$
 r=2\cdot10^{-22}+(729\cdot3+1)\,50000/S.
$$

The effects have order 27, so the residual operator norm is at most
$27r$. Even using one for the inverse norm and two for the trace
norm of a Pauli difference, $54r<10^{-19}$. The code widens every
baseline and contrast by $10^{-19}$ before interval evaluation of
the determinants, inverses and probability bounds.

## Control · Remove only the ready filter's phase

For this artificial control replace each ready amplitude by its modulus.
Retain the same probabilities at a given input, all turns, weights,
prices and pay rules. Define

$$
 c=(1+\sqrt5)/4,\quad s=\sqrt{1-c^2},\quad
 U=\begin{pmatrix}1&0&0\\0&-c&-s\\0&-s&c\end{pmatrix}.
$$

Complex conjugation followed by $U$ exchanges ports 0 and 5, fixes
port 1 and reverses each pulse sign. Direct substitution in the
[triplet projectors](current.py) gives
$U\overline{P_0}U^t=P_5$ and $U\overline{P_1}U^t=P_1$.
It fixes the ground direction and commutes with the real filters.
Exchange the homes 4 and 6. The face contact subsets and the incident
edge list with swapped ports have unchanged weights on the three
retained homes. Both settings have equal weight. The transformed
history therefore has the same source answers and stopping counts,
with the two recipients interchanged. The upper partners need only
their fixed readiness.

On the launch plane this antiunitary reflects the Bloch vector in
the plane normal to $(c,0,-s)$. Antipodes on that axis have identical
**joint** laws of both counts. Their difference in $p_6-p_4$ lies
in $[4.4226,4.4227]\times10^{-6}$. A nonzero two-by-two minor on each clock
certifies rank at least two. The
reflection bounds it above by two. In Duet the successful filter has
relative phase $e^{i/16}$ between ground and score one. Conjugation
reverses that phase, and the full-rank clock comparison detects the
loss of the symmetry.

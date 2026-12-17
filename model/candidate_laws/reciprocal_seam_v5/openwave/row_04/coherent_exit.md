# What if only the two end contacts ask?

**2a · One excursion.** Conditional on a recorded departure toward
an end $d$ contact intervals away, let $q_d$ be its chance of detection
there before the next detection at the source. Keep both detectors
active but leave all intermediate turns coherent. Then

$$
q_1=1,\qquad q_{d+1}=\frac1{4-2q_d},\qquad
q_d\downarrow1-1/\sqrt2.
$$

The probabilities through eight intervals are
$1,1/2,1/3,3/10,5/17,17/58,29/99,99/338$.
Recording every intermediate position gives the fair walk $1/d$.
At four intervals the two differ by .05, resolvable at absolute
errors below .025. For a source with ends at distances $u,v$, asking
again after each return gives mean right departures
$1/(q_u+q_v)$, since each source departure chooses a side fairly.

[Exact fractions](coherent_exit.py) · [Checks](test_coherent_exit.py) ·
[World survey, registrations and direct finite tails](../../research/holography/common/settled/walk/README.md)

**2b · Appointments.** The survey uses v5 Level 202 job
`20261216-v5-r13952-02`, shot zero, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Use the [ten homes](../baryons/GUIDE.md) or the eight through fork 204,
with suffixes 550,729,731,730,777,782,783,780 after adding 1600534000.
The archive and seven receivers locate the contacts. These are simulated
follow-ups. Supply one neutral 4 among vacancies, blank links, path
isolation, held exterior, activation and the specified measurements.
Index a contact by its left seat. At the source record the departure
side. Keep launch failures separate. At each appointment of source
or destination check its two incident seats **before** the turn.
Stop at first presence. A miss leaves the interior coherent. This
differs from asking once at a fixed late stop.

## Why the calendar drops out

Every edge acts once in a repeating list of disjoint layers. After a
turn each outgoing component next encounters the neighbouring contact
on that side. The delays for any such step and its reverse sum to one
period. For the same departure and arrival, cancel adjacent reversals
until only the unique straight path remains. Each cancellation removes
one period and two steps. Thus all paths to a particular contact at a
fixed step number arrive at the **same appointment**, and two different
step numbers there cannot coincide. They differ by whole periods.
This permits adding amplitudes at each step, then adding first-hit
probabilities across steps. Idle phases vanish here. The registered
stay and swap amplitudes are $(1-i)/2,(1+i)/2$. Removing their common
phase per scattering gives reflection $r=-i/\sqrt2$ and transmission
$t=1/\sqrt2$. It cannot change interference at a fixed step.

## Sum every reflected amplitude

Let $R_n(z)$ generate reflections of a chain of $n=d-1$ internal
scatterers, with coefficient $k$ for first return after $2+2k$
steps. Set $R_0=0$. The first scatterer reflects immediately or
transmits twice with any number of additional returns from the chain.
Each trip to that chain and back adds a round trip, so

$$
R_{n+1}=r+\frac{t^2zR_n}{1-rzR_n}=\frac{r+zR_n}{1-rzR_n}.
$$

This map sends the closed unit disk into itself since
$|1-rw|^2-|r+w|^2=(1-|r|^2)(1-|w|^2)$ for imaginary $r$.
Inductively $|rzR_n|\le1/\sqrt2$ on that disk. Thus the rational
functions have no poles there.

Put $F_n=R_n/r$, so $F_{n+1}=(1+zF_n)/(1+zF_n/2)$.
For $|z|=1$, $D(F)=zF-\bar F-(z-1)|F|^2$ obeys
$D(F_{n+1})=D(F_n)/(2|1+zF_n/2|^2)$ by multiplication.
Hence $D=0$. Put $F=F_n$ and $c=F(1)$ real. The function
$B=(zF-c)/(z-1)$ has a removable singularity at 1. On the circle
$B+\bar B=|F|^2+c$. Averaging gives
$2B(0)=2c=\operatorname{mean}|F|^2+c$.
Parseval therefore gives total return probability $c/2$.
Absorption below yields $q_d=1-c/2$. Substitution gives the
recurrence, decreasing from 1 to its smaller fixed point.

## A separate check on the source clock

For $n>0$ let $K$ act on the two incoming directions at each internal
scatterer by scattering and shifting one step, dropping exits.
Then $I-KK^*$ projects onto the two missing incoming directions at the
ends. No eigenvector of modulus-one eigenvalue survives. Its leftmost
external incoming component vanishes and its outgoing loss must vanish.
Nonzero transmission forces its other input there to vanish too.
Repeat along the line. Hence $K^j\to0$, giving certain absorption.

Sum $K^j(I-KK^*)(K^*)^j$ over $j\ge0$. The trace telescopes to
$2n$. This counts the two injections' summed survival probabilities
before each internal encounter. By reflection symmetry each has mean
$n$ encounters. Including the last step, mean step count $N$ is $d$,
also true directly for $d=1$.

For a return the source counts $J=N/2$ additional appointments,
including empty ones. For a far hit use a separately monitored straight
acknowledgement back to the source, giving $J=(N+d)/2$. Keep failures
and apply the original side weights, since the probability of this
acknowledgement is $2^{-d}$ conditional on a far hit, independent of
the outward history. The corrected mean is **$d(1+q_d)/2$**.
The step number here is an index for amplitudes. The source measures
appointments. This identity alone assigns no physical duration, area,
binding or survival on a different apparatus.

The tests cover all 114 directed source/end choices on the two
schedules using exact dyadic hit and survival bounds. They also add
amplitudes by arrival appointment on both longest arms in each direction.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
.venv/bin/python -B -m "$p.coherent_exit"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_coherent_exit"
~~~

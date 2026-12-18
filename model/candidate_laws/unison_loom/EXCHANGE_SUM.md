# Can an exchange time the charge on its own?

**Observers 0 and 319 can challenge a clock that only runs
before the last write.** The 1,473 charged exchanges on four
settled Loom spheres constrain the **sum** of the two hand
rotations, even if each contact adds an unknown opposite
twist to the two hands. The measured signs still allow the
single to take the entire last rotation. No rest energy or
particle identity follows.

[Reader](exchange_sum.py) · [Static frames](exchange_frames.py)
· [Checks](test_exchange_sum.py) · [Finite algebra](ExchangeSum.lean)
· [A proposed comparison at the same home](RETURN_FRINGE.md)

## 1 · What crosses?

Use the paired active records in the [Loom release](manifest.json),
LF SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
[Check the files and both deliveries](charge_choice.py).
[Follow the hands](TRAVEL.md) from preparation or reset to
each sign through write 52 or the earlier active end. Each
[reciprocal pair](EXCHANGE_METER.md) swaps once. Keep one
vacancy or double and one single whose loads at the start
agree with the loads at the hands' respective destinations
at the end. Strict repair takes a vacancy and a double to
two singles. A hand following subsequent swaps cannot get
its lost charge back. The next opening or final load
independently checks the selection.

| History | Through | Reciprocal | Vacancy | Double | Kept |
|---|---:|---:|---:|---:|---:|
| L2-6093 | 52 | 349 | 189 | 140 | 329 |
| L2-7093 | 52 | 400 | 161 | 217 | 378 |
| L2-8093 | 52 | 427 | 107 | 300 | 407 |
| L2-9093 | 44 | 375 | 279 | 80 | 359 |

The four preparations are pooled externally. Within each
pair take the charged hand first. The last write contains
the crossing and may include waits. Ages $a,b$ count writes
since reset. They do not measure durations.

## 2a · What the signs resolve

Keep the [calibrated analyzers](EXCHANGE.md) and the
measured transfers. The plus probabilities are
$p_j=A_j+\Re(C_j e^{-i\phi_j})$. Allow any opposite
extra central phases on the two arms, different at every
exchange. The sum $S=\phi_1+\phi_2$ survives. This assumes
the same other rotations, preparation and response, with
no feedback from signs to settings or paths.

For a proposed range of S and a direction $(u,v)$, the
largest possible $up_1+vp_2$ is

$$
uA_1+vA_2+
\max_S\sqrt{r^2+s^2+2rs\cos(\arg(C_1 C_2)-S)},
\quad r=u|C_1|,\quad s=v|C_2|.
$$

Set $\phi_2=S-\phi_1$ and maximize the resulting sinusoid
in $\phi_1$. Check the endpoints and interior extrema in S
with either sign of $rs$. A zero coefficient removes the
cosine term. Add $10^{-7}$ to the cap B for roundoff and
[transport error](exchange_calibration.json). The latter
is below $5\times10^{-11}$ per arm. The statistics use
floating point.

Select one of 32 equally spaced directions by largest
forecast excess over B in units of forecast standard
deviation. Use independent forecast probabilities from
the [984 L1 signs](clock_fit.json) at 0.525344105 radians
per write. For the two plus indicators $Y_1,Y_2$ use

$$
F=1+t(uY_1+vY_2-B).
$$

Choose $t\ge0$ by 24 bisections on the derivative of
forecast mean log F, keeping F positive on all four
outcomes. Neither direction nor stake reads L2 sign values.
Even correlated arms have mean F at most one under the cap.
Assume independent pairs conditional on the settings and
rates, or the same conditional bound given previous pairs.
Then $\prod F$ has mean at most one.

To allow k exceptions, give each exchange its unrestricted
cap $B_0=uA_1+vA_2+|r|+|s|+10^{-7}$. Subtract the k largest
$\log(1+t\max(0,B_0-B))$ from the total log score. This
covers every fixed choice of k exceptional phase sums.

Allow a common earlier rate $\alpha$ anywhere on the circle.
For each of 64 closed cells take the full interval of
$S=(a+b-2)\alpha$ and minimize the total log score over
cells. A true rate lies in at least one such cell. Rejecting
all cells requires rejecting that cell. Each named test uses
$\log(1000)$ plus $10^{-6}$ as threshold by Markov's
inequality. These are retrospective comparisons of reused
records. The 0.001 bound is per fixed test under its
hypotheses and does not cover research choices across tests.

| Tested sum or subset | Minimum log score |
|---|---:|
| Zero on every write | 35.307 |
| Earlier rate free, zero in last write | 9.058 |
| Same with four exceptions | 7.095 |
| Same with five exceptions | 6.645 |
| Last sum within 0.1 radian of zero on every exchange | 6.734 |
| Only the 1,292 fresh charged hands, zero last sum | 8.487 |
| Only the 504 pairs with both hands fresh, zero last sum | 3.740 |
| Drop the first write, zero last sum | 5.378 |
| Drop L2-6093, zero last sum | 5.124 |
| Earlier rate fixed at L1, last sum between zero and one L1 turn increment | 2.666 |

The fresh charged subset needs a common earlier rate only
for singles. Removing L2-6093 or the first writes loses
the exclusion. Under one common rate for all writes the
256-cell cover retains $[17\pi/128,25\pi/128]$ radians.
With $S=(a+b-2)\alpha+\beta$ a 96 by 96 grid retains the
following projections in units of $\pi/48$.

| Parameter | Retained cells including boundaries |
|---|---|
| Earlier rate $\alpha$ | [2,15], [16,17], [47,48] |
| Last sum $\beta$ | [2,30] |

These are outer sets modulo full turns. Projecting can
retain combinations rejected by the joint test.

## 2b · What exact probabilities would determine

Suppose an alternative matches **both conditional
probabilities** of every pair. This assumption is stronger
than matching sampled signs. Set $\theta=\pi/6$,
$z=C e^{-ia\theta}$ and $w=e^{i(\phi-a\theta)}$ on an
arm of age a. Clearing the denominator in the equality of
real parts gives $(w-1)(\bar z w-z)=0$. Thus the allowed
products of two w's are $1,r_1,r_2,r_1r_2$ with
$r_j=z_j/\bar z_j$.

For each charge sign on each history, compare two pairs
of the same ages. For (1,1), (1,2) and (2,2) the reader
finds witnesses with $|C|>0.01$ and all 15 distances
other than the native comparison above 0.015. For instance
on L2-9093 the fresh vacancy exchanges from 27 to 26 and
129 to 131 at write 1 give a margin above 0.169.
The common product must be one. If the total is
$\beta+(a-1)\alpha_c+(b-1)\alpha_s$, the three sums
give $\beta=2\theta$, $\alpha_s=\theta$, $\alpha_c=\theta$
modulo full turns by subtraction. Each history and charge
sign can have separate rates.

### Can observers assign the final rotation to the charge?

With an independent opposite twist per exchange, adding
any angle to the charged increment and subtracting it from
the single can be undone by changing the twist. Even the
complete sign law permits zero charged increment.

Now require a fixed reciprocal twist per link, allowing
different twists for vacancies and doubles. Use only fresh
charged hands. Pair opposite directions on each link in
write order for the same charge sign. No sign is reused
within this comparison. With a constant charged increment
per sign and history, the product measures twice its
deviation from $\theta$ modulo a full turn. Two such pairs
per sign and history suffice by the same root test, with
separation above 0.09. This leaves a half-turn ambiguity.
The 146 actual pairs score only 0.123 for zero charged
increment. They cannot resolve it at the stated threshold.

A further restriction resolves the half turn for the exact
probabilities. Assume the extra phase is a difference of
fixed home angles, common to both charge signs. On an odd
cycle of fresh charged observations of one sign, invert
the phase for each edge read backwards. The home angles
cancel. An extra half turn would give product $-1$.
Enumerate both roots on every edge. The table gives lower
bounds on the distance of all products from $-1$.
These are cycles of comparisons across writes.

| History | Mark | Homes in cycle, closing back to first | Distance |
|---|---|---|---:|
| L2-6093 | Vacancy | 136, 292, 295, 294, 213, 215, 212, 200, 272 | 0.00044 |
| L2-7093 | Double | 160, 224, 208, 192, 176 | 0.0074 |
| L2-8093 | Double | 0, 64, 48, 32, 16 | 0.053 |
| L2-9093 | Vacancy | 120, 256, 184, 196, 276 | 0.035 |

Compare the two signs on one shared directed link by dividing
their roots. The distance from $-1$ exceeds 1 on each
selected link. The other sign must have the same parity.
The code prints links and signed write addresses. At
$|C|>0.01$, an error of $10^{-9}$ per coefficient moves
each reflected root by less than $3\times10^{-7}$ by
the triangle inequality. Even nine such errors leave the
smallest separation positive. This pins the final charged
increment modulo whole turns under the home convention.
A phase around a loop or a changing calibration can break
the argument. None of these comparisons determines a
proper duration or the part spent in flight.

## Replay

~~~sh
python -B -m model.candidate_laws.unison_loom.exchange_sum --full
python -B -m model.candidate_laws.unison_loom.exchange_frames
python -B -m pytest -q model/candidate_laws/unison_loom/test_exchange_sum.py
~~~

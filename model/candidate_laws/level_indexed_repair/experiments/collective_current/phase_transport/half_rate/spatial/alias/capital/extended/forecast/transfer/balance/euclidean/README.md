# A second rhythm at fixed prices and fixed local readings

**2a · OW-03 and OW-30 · Retrospective.** U records the same sixteen
answers, 1010 repeated, on every left-only grant. Even holding U’s
post-release book and all four [purchased bills](../README.md) fixed,
a comparison of six directed edges gives a squared circulation of
**1 or 4** at intake three. Its correlations predict later readings
through intake thirteen. The prediction then fails on one mounting.

## A comparison U can date

Use the [original continuations](../accounts.json.gz) and [six further
marks](../later.json.gz), with one grant at the left supplier. Count
the completed intakes after release at U, 65180 on bounded Level 202 or
2034 on complete Level 5. Follow the oriented loop back to U.

    65180 → 65183 → 65176 → 65155 → 65158 → 65157 → 65180
     2034 →  2039 →  2036 →  2043 →  2046 →  2045 →  2034

At each intake take U's new entries and trace back through the 52
post-release books. Include earlier local entries and the issue behind
each receipt, matching endpoints, ordinal and payload. Stop at the
panel boundary. Count loop issues newly included since the previous
intake, forward minus backward. Square that signed current to get Q.
The joint reading requires comparison of records.

At the cut on the right arm let z indicate that reader’s companion
payment and let y be its supplier's last intake size minus one. Starting
at U's intake three, predict Q by repeating

$$
1+3y,\quad 4-3z,\quad 4-3z,\quad 1+3y.
$$

Fix mounting, scan, appointment, the first two launch letters and z.
The two remaining launches give opposite y and distinct first Q. The
checker compares the four actual prices and U's entire post-cut page
including payloads. Both agree in every such pair. The loop can see
the right preparation through its shared edges. This does not imply
that changing the right preparation sent a signal to U.

## A lag test with a withheld continuation

Use the sign $F=(2Q-5)/3$. Give one vote to each of 64 launches at
each of four origins, intakes 3 through 6. Do this separately per
appointment and mounting. Both scans reproduce the measurements.
Write $C_k$ for the mean product of F at an origin and k marks later.
The first four values, using only intakes through nine, are

$$
C_0=1,\qquad C_1=1/2,\qquad C_2=0,\qquad C_3=1/2.
$$

**Positive transfer fails.** A stationary Euclidean correlation
$C_k=\langle f,T^k f\rangle$ with self-adjoint T requires
$C_0C_2\ge C_1^2$. The reflection matrix already has determinant
$-1/4$. This also excludes any nonconstant instantaneous scalar function
of Q on the two values. For $a+bF$ the same determinant is
$-b^4/4$ because F has zero mean at all three dates.

The discrepancy has a sharp size. With $C_0=1$ fixed, matching both
$C_1,C_2$ to error at most $\epsilon<1/2$ requires
$\epsilon\ge(1/2-\epsilon)^2$, hence
$\epsilon\ge1-\sqrt{3}/2$. A single decay factor
$(\sqrt{3}-1)/2$ attains that bound for these two lags.

**Real-time stationarity predicts a return.** In a stationary extension
with a unitary shift, write $C_k$ as the mean of $\cos(k\theta)$ under
a positive normalized spectrum. Put $x=\cos\theta$. The observed
products give $E[x]=E[x^2]=E[x^3]=1/2$. Thus $E[x^2(1-x)]=0$.
Only 0 and 1 remain, each with weight one half. The sampled phases are
constant or a quarter turn in either direction. This forces $C_4=1$
and hence repetition at lag four on every positively weighted record
within a stationary fit. As a control, weights 1/5 and 4/5 at
$x=-1/2,3/4$ fit the first three products but predict $C_3=-1/4$.

The checker verifies the full matrix of shifted products through intake 13. All **512** records repeat
through intake 13, including the four held-out intakes 10–13. The formula
passes through 16 on **416 of 512** records.
On complete Level 5 at the fourth appointment, 64 first miss at intake
14 and 32 at 16. There $C_8=3/4$ instead of 1. The counts include both
scans. The fitted law of repetition can be implemented by a classical
cycle. Nothing requires the real-time shift to be a positive contraction.

Run `python3 -IBS read.py` here. The weights, panel and observable are
analysis choices. Equal elapsed intervals require the separate [timing
hypothesis](../TIMING.md). The spectral statement concerns mark shifts,
leaving missed turns and the relation of frequency to energy open.

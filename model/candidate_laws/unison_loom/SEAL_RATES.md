# Does the hand keep turning after the last transfer?

**2a · Yes, under the Loom analyser calibration.** On four
320-home settlements, 66 homes read and reset their hands in
the last active write. Their next signs challenge a hand
that stops there, even allowing five percentage points of
detector error. The 21 charged homes alone also distinguish
these possibilities. They leave many possible rates.

**2b · The comparison with travel works within level 2.**
Using single loads alone, a common first-turn clock fails
a comparison of the active and final signs on two proposed
placements. The test allows a different unknown turn during
quiet active writes. The motion, the placements and the
conversion from deliveries to proper time remain hypotheses.
[Two returning vacancies](SEAL_RETURNS.md) show how an
additional whole turn can change the answer.

[Local reader](seal_clock.py) · [Rate comparison](seal_rates.py)
· [Travel comparison](seal_returns.py)
· [Checks](test_seal_rates.py) · [Finite algebra](SealRates.lean)

## 1 · What is available at each home?

These are the same 1,600 local signs as in the
[flight and waiting comparison](SEAL.md). The two tests share
one reader. Count each sign once. Here the question is whether
the rate inferred at rest also accounts for the travelling hands.

Use all eight [Loom settlements](manifest.json), manifest SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
The [two receivers](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_dwell/read.py) at addresses
0 and 79 on level 1, and 0 and 319 on level 2, compare the
same active history. The [delivery rule](../../archived_laws/unison/versions.py)
keeps the final sign local. The pooled results below are an
audit of separate detector records. Neither receiver gets
the other homes' final signs. Every home can check its own
contribution.

Check the three file hashes at each booking, the receipts,
the active roots and the terminal commitments. Count D local
delivery updates including the first empty check. The tests
reconstruct all 1,600 arrival lists by shortest paths, check
each terminal root and try a changed sign. D is the largest
distance in contacts plus one. It is 12 throughout level 1
and 22, 23 or 24 at 800, 240 and 240 homes on level 2.

## 2a · Read one silent interval

Start at the last active reset at that home, or at preparation
if there is none. Count A subsequent active writes. A transfer
in any slot triggers a read and reset even if a later transfer
undoes it. Thus the hand never exchanges places in these A
writes. Keep all three [ordered port turns](law.py) per write.
Only their opening differences matter. No evolved link, remote
trajectory or extrapolation of the active transport beyond
write 52 enters this calculation. Delivery has just the
[central increment](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/law.py).

The central increment commutes with the port turns. Apply the
turns to the reset word alone. Call the resulting components
at indices 0 and 3 x and y, multiplying y by \(-i\) at odd
addresses. For a common active increment \(\alpha\) and a
common delivery increment \(\beta\), the sign probability is

\[
 p_+=b+\Re(c e^{-i(A\alpha+D\beta)}),\qquad
 b=(|x|^2+|y|^2)/2,\quad c=\bar x y .
\]

An independent calculation uses the other contact order and
the port projectors, with different increments in the two
stages. It agrees within \(10^{-12}\) on every home.
The angle \(\theta=\pi/6\) is part of the apparatus. It is
neither an inferred energy nor a physical time unit.

**Can two rates be distinguished in principle?** At each pair
of addresses below the exposures (A,D) agree and the two
rows \((\Re c,\Im c)\) have determinant greater than 0.043.
Two conditional plus probabilities then fix both cosine and
sine of the accumulated phase. Subtract the origin phase
from its two neighbours to recover both rates modulo full
turns. One sign supplies much less information.

| Booking | (A,D) | Homes there | At (A+1,D) | At (A,D+1) |
| --- | --- | --- | --- | --- |
| L2-6093 | 4,23 | 251,123 | 199,99 | 120,248 |
| L2-7093 | 1,22 | 318,118 | 177,25 | 27,179 |
| L2-8093 | 1,22 | 81,198 | 268,92 | 279,39 |
| L2-9093 | 11,22 | 246,170 | 298,252 | 171,59 |

## 2a · Test a frozen hand before fitting rates

Use A = 0. The forecast p uses the [984 separate level 1
signs](CLOCK_FIT.md) giving 0.525344 radians per write.
Project p onto the frozen probability interval
\(p_+(0)\pm0.05\), obtaining q. Use the
[conditional score](ROUTE_CLOCK.md) with factors \(p/q\)
for plus and \((1-p)/(1-q)\) for minus. For any allowed
probability r the mean factor minus one is
\((r-q)(p-q)/(q(1-q))\le0\). The log scores below use
natural logarithms.

| Level 2 at stop | Homes | Plus | Expected at forecast | Log score |
| --- | ---: | ---: | ---: | ---: |
| Single | 45 | 42 | 37.97 | 5.58 |
| Vacancy or double | 21 | 19 | 17.90 | 7.03 |
| Combined | 66 | 61 | 55.87 | 12.61 |

On level 1 the declared rate accumulates a whole turn.
A frozen hand gives exactly the same probabilities. All
42 last-write resets there score zero with the allowance.

## 2a · Does charge shift a resting hand?

An exact control uses only the 66 level 2 resets at stop. Compare
like bookings, delivery counts and analyser bases. Under
exchangeability of signs within each group, condition on
the number of minus signs. This removes the unknown common
probability in each group. Assume independent groups.
Every informative group has one minus and D = 22.

| Booking | Basis | Homes | Charged | Minus at a charged home |
| --- | --- | ---: | ---: | ---: |
| L2-6093 | Odd | 5 | 2 | 0 |
| L2-7093 | Even | 3 | 1 | 1 |
| L2-8093 | Even | 7 | 2 | 0 |
| L2-9093 | Even | 12 | 5 | 1 |
| L2-9093 | Odd | 10 | 2 | 0 |

Test a small reduction of the relative phase at charged
homes near \(22\theta\). It would increase the probability
of minus at even homes and decrease it at odd ones. Count
charged minus signs in the even groups minus those in the
odd groups. The result is two. Each of the 12,600 ways
to locate the five minus signs is equally likely under
the hypothesis. Convolving the five counts gives an upper
tail of \(67/450\). Direct enumeration agrees. Doubling
the smaller inclusive tail gives 0.298 to three decimals.
The comparison leaves zero shift open. It combines both
signs of charge and has little power against small shifts.

## 2a · Account for every rate in the first turn

Condition on the openings, transfers and detector settings.
Signs do not affect that design. Use the law's independent
draws given the design. For each proposed pair of rates use
the likelihood of the fixed forecast divided by the proposed
likelihood. Its conditional expectation is at most one.
Retain all pairs scoring less than \(\log 20\) against them.
The projections of this joint 95% set have the following
outer bounds in radians, using the level 1 forecast.

| Level 2 sample | Active | Delivery |
| --- | --- | --- |
| All 1,280 | 0.5181–0.5285 | 0.5181–0.5377 |
| 1,259 singles | 0.5173–0.5281 | 0.2477–0.2558 or 0.5188–0.5404 |
| 21 charged | A = 0 | 14 bands |

With shared rates the active to delivery ratio lies between
0.965 and 1.018 on these branches. Equality remains possible.
On the charged sample the forecast scores between 0.561
and 0.565 against the best rate in 0.247–0.256. The lower
bound uses cells and the upper bound uses 0.247 directly.
Whether this band survives depends on the forecast.
Allowing separate rates for charged homes leaves a tie.

**Continuous bound.** For a minus replace \(b,c\) by
\(1-b,-c\). On a rectangle of half widths w and h about
the trial pair write \(z=c e^{-i(A\alpha+D\beta)}\)
at the centre and \(R=Aw+Dh\). Taylor's inequality bounds
the observed probability by

\[
 u+\Im(z)(A\delta\alpha+D\delta\beta),\qquad
 u=b+\Re z+|z|R^2/2+10^{-9}.
\]

Use the log tangent at u. Where the constant cap
\(b+|c|+10^{-9}\) is smaller than u, use its log alone.
Sum the two signed slopes over observations before taking
absolute values and multiplying by w and h. Subdivide the
full angle square into four children at each of 14 stages,
discarding boxes only when this upper bound misses the log
threshold by more than \(10^{-7}\). The charged test alone
uses 32,768 one-dimensional cells. The arithmetic is floating
point. All tests are retrospective with individual error
bounds and no correction for choosing questions on these runs.

## 2b · Compare travel and rest without equating two levels

Use only the four level 2 bookings. Keep the 1,259 seals
at single loads and the 4,390 [active signs](TRAVEL.md)
starting with a single load through write 52 or the earlier
stop. The two sets contain different signs. Both forecasts
now use the declared \(\pi/6\). The existing transport reader
also cross-checks its coefficients at the level 1 angle.
That check supplies no phase or duration to the test.

Consider these hypotheses together.

* All delivery updates are comoving rest periods of unit
  duration. The common nonnegative intrinsic rate w belongs
  to \([0,2\pi]\). The terminal analyser has \(\beta=w\).
  The quiet active increment \(\alpha\) can be any **common**
  angle. An arbitrary phase per silent interval is outside
  the test.
* Each active write also spans one comoving period. Keep the
  calibrated analyser and [route length bounds](ROUTE_CLOCK.md).
  Allow either placement per sign. Let each moving hand
  turn by at most w radians per unit of its own proper time,
  in either direction. The appointment times may change.

For \(w\ge0.55\) use the terminal likelihood alone. After 13
subdivisions every box surviving a log threshold of 4.3 has
delivery rate in 0.2431–0.2601 or 0.5161–0.5431. This covers
both branches. For \(w\le0.55\) use only the travelling signs.
Project each forecast onto the range allowed by the proper
duration bound times 0.55. The log score is 14.048 or more.
Thus for **every** proposed pair at least one test specified
by that pair scores at least 4.3. Under the true pair its
test has mean factor at most one. The probability of this
joint discrepancy is at most \(\exp(-4.3)\) for a fixed
question. No independence between the two panels is needed.

| Maximum moving rate when w ≤ 0.55 | Fixed appointments | Free times | 80% of length | Home endpoints only |
| --- | ---: | ---: | ---: | ---: |
| 0.55 | 18.50 | 14.05 | 4.01 | 0.18 |
| 0.63 | 6.90 | 4.08 | −0.11 | 0.03 |

The second row allows the moving rate to be as large as
\(63/55\) times the rest rate. The free-time test still
scores above 4.07 over the whole first turn. Using only
the last home displacement is inconclusive. The separate
[seam clock](IMPULSE_CLOCK.md) measures exposure of a loop
to a transfer. Equating that with a proper period of this
hand would require another comparison.

The terminal operation advances the same two components
regardless of charge. A phase multiplying the entire word
at fixed load cancels from b and c. The signs therefore
cannot measure an additive energy that acts only by such a
phase. An independently calibrated comparison sensitive to
relative phase between loads would be a different instrument.

Run from the root with

~~~sh
python -B -m model.candidate_laws.unison_loom.seal_rates
python -B -m model.candidate_laws.unison_loom.seal_returns
~~~

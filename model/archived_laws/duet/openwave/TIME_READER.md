# From return times to an independent work reading

**Home 0 can predict a later work measurement using only the
time its sign takes to return.** Four launch settings suffice.
After each launch, keep every history through the first refund.
For one preparation the predicted chance of work tag 0 at home 15
is .188839. Removing the inferred triplet coherence gives .254124.
The native detector gives .188839.

This is an identification from exact probabilities in the Duet
model. It requires repeated preparations. One elapsed count cannot
give a phase. The short time differences that establish uniqueness
would be hard to estimate by sampling.

[Calculation](time_reader.py) · [Predictions](time_reader.json) ·
[Joint timing law](RETURN_TIME.md) · [Visible components](CARRIED_CURRENT.md).
From the repository root run

~~~sh
python -m model.candidate_laws.duet.openwave.time_reader
~~~

## 2a · Four ways to launch the sign

On the complete L0 surface start with blank edges, a double at
0 and a vacancy at 13. Also repeat with both signs reversed.
Homes 0 and 1 each have reserve 3.5 and every other home has 3.
Prepare the same unknown hand at 0 for all four settings.
The others begin at $e_4$. Match this prefix of the free lottery.

1. A load question on 0–1 has the setting that holds the sign.
   Home 0 is ready. Home 1 either waits ($k=0$) or is ready ($k=1$).
   In the latter case the sign turns without moving.
2. Two accepted payments move one half from 1 to 0 and then from
   0 to $j$. Choose $j=6$ or 4. They give launch ports 0 and 5.
3. An accepted load question moves the sign from 0 to $j$. Keep
   work reply 3 and phase reply 4 at the new single at 0.
   These answers test the other hand. No sign tag is selected.

The lists at 0, 1 and $j$ contain only these questions through
each home's last event. The launch probability includes both
the lottery and all required detector outcomes. It ranges from
about $1.8\times10^{-9}$ to $3.3\times10^{-8}$ per opening in the
illustration below. Launch frequencies are excluded from the fit.

After launch all prices are at the floor. The [one-edge
argument](row_04/CONFINED.md) leaves a single possible displacement,
the reversal that refunds one unit. With the opposite at 13, no
cancellation can intervene. Count $N_0$ on 0's clock from the
question after launch through the refund, using ready answers.
Measure $P(N_0>n)$ at three deadlines in each setting. Include
all earlier holds, waits and other questions. The observed pair
is the same until refund. The [other clock](RETURN_TIME.md)
at $j$ gives the same geometric law on every input.

## 1 · Why these times determine the readable part

The sign has four ready answers in preparation at prices
$3.5,3.5,4,3.5$. The optional turn is on port 1. It commutes with
the score filters. Hence the state inferred from all arms has
the **same** initial conditioning. With $g$ the score operator
the filter is

$$F=\exp[(-1/2+i)(14.5-4g)/16].$$

Let $X$ denote the hand after that common filter and normalization.
The launch applies the known optional turn followed by the known
outward turn. Call their product $L$. Only the three-by-three
triplet block of $X$ and the total weight in the doublet can matter.
The [upper bound](CARRIED_CURRENT.md) applies here as the opposite
cannot meet this sign before the refund. The filter is invertible
and respects both blocks, so the same components can be recovered
at the opening by inverse filtering and normalization.

Use the [two-clock derivation](RETURN_TIME.md) with the second
clock ignored. Let $R$ and $W$ be the ready and wait maps of the
traveller at $j$, $B=R+W$, $H$ its turn on a hold, and $d$ the
constant ready probability at 0. With $I$ the identity map, the
following maps sum survival through a proposal touching either
home, with respectively zero or one tick at 0.

$$
 Z=.34[(1-d)I+B]+.32(1-d)B,
 \qquad
 A=d[.34 I+.32 B+.052(H-2I)R].
$$

The subtraction removes the unturned hold and the exit. The new
hold is turned. Arbitrarily many events without a tick give
$S=A(I-Z)^{-1}$ for survival through the next tick. Thus

$$
 P(N_0>n)=\operatorname{tr}\!\left[X L^\dagger (S^*)^n(I_5)L\right].
$$

The executable checks the transfer, the full triplet hold and refund
effects, and the absence of any competing displacement. It sums
the forward maps in 25 coordinates. Independently it propagates
the effects backwards, using entrywise division for the inverse
since $Z$ is diagonal on matrix entries.

**Three deadlines suffice.** Include normalization, then take
$n=1,2,3$ in all four settings. The resulting thirteen linear
functionals span the ten real coordinates above, including the
trace. The checker builds these effects for both signs using
[interval turns](current.py) and eliminates ten columns with
pivots whose enclosures exclude zero. The rank follows without
choosing a numerical tolerance.

Two deadlines give at most nine rows including normalization.
They cannot separate arbitrary mixtures in this family. For
example, take a null direction through the equal mixture of
three lower levels and one upper level. The [receipt](time_reader.json)
gives a pair agreeing to numerical precision at the first two
deadlines. For the double they differ by only about
$5.31\times10^{-7}$ at the third, yet give .247726 and .298728
on the first work test below. This dimension count concerns
these settings and arbitrary mixtures. It is no minimum for
pure preparations.

## 2b · Predict a second instrument

For a numerical demonstration use the ray proportional to
$(1,1,i/2,1,0)$. Use survival probabilities at ticks 10, 28 and
54 and reserve tick 16 in every arm. These longer deadlines
improve conditioning. The smallest singular values in the
coordinates of the program are .0000555 and .0000657 for the two
signs. In particular, an error vector of Euclidean norm $\epsilon$
in the fitted data can amplify to roughly $18000\epsilon$ in
the double's linear inversion. The supplied ray generates the
test data. The inversion takes only the twelve timing probabilities
and normalization as data.

Now repeat in a **separate preparation** with the opposite sign at
15 instead of 13. Use $k=0$, $j=6$. The launch record and its
conditioning on the travelling hand are unchanged. Match an
immediate both-ready encounter between 6 and 15. This is a
destructive comparison. Read work reply 0 at 15, summing over
work at 6 and all later phase answers. Test both settings.

| Sign at 0 | Setting | From timings | Native detector | Erase triplet coherence |
| --- | ---: | ---: | ---: | ---: |
| Double | 0 | .188839 | .188839 | .254124 |
| Double | 1 | .220417 | .220417 | .249394 |
| Vacancy | 0 | .249428 | .249428 | .249561 |
| Vacancy | 1 | .325389 | .325389 | .257197 |

The prediction applies the outward turn and one ready filter
to the reconstructed hand, normalizes, and applies the turn on
6–15. A ground probability $p$ gives work-tag probability
$(1-.6)/3+.6p$. The strict sign and link act by common phases
within each block on this input with a doublet partner. That
partner can take additional doublet turns before the encounter
without changing the reading. Every prediction at tick 16 and
at 15 agrees with the separate calculation within $2\times10^{-10}$.

**OW-02, OW-03 and OW-30.** The waiting record carries enough
information to predict a phase-sensitive response in another
experiment. The preparation, comparison maps and meter calibration
are supplied. Timing here has an explanation in terms of changing
readiness. The [rest-frequency theorem](../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
assumes a mass and a frame. The [dispersion test](../../../candidate_laws/REQUIREMENTS.md#ports-current-and-matter)
still needs independently measured kinetic work, momentum,
wavelength and clock units. A hidden classical memory with the
same timing and detector statistics would pass these comparisons.

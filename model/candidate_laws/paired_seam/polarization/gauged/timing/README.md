# Can three observers compare their clocks during a release?

Observer 0 prepares a neutral signal. Observer A counts what arrives.
In fresh trials 0 moves the launch or A moves the reading by a known
number of **its own** ticks. The two sets of changes reveal the ratio
of their tick lengths. A repeats the comparison with C. Withhold the
direct reading between 0 and C until the other two have predicted it.

In these examples the clocks run at three different rates. At an
absolute error of $10^{-4}$ in each contrast, the flip counts alone
distinguish the three rates on every sphere. With a much tighter
error of $10^{-10}$, a known contact unit and the full set of counts,
the observers can time a [four-component signal](../BALANCED.md)
and predict two distinct deficits at both receiving homes.

These are finite calculations of Born means and their implications
on [Paired Seam with cyclic links](../README.md). The release,
controls and shifts are supplied. There are no measured Collider
outcomes for this law. Run the calculation from the repository root.

~~~sh
python -m model.candidate_laws.paired_seam.polarization.gauged.timing
python -B -W error -m pytest -q model/candidate_laws/paired_seam/polarization/gauged
~~~

The [report](__main__.py) gives each archive SHA-256, the appointments
used to generate the counts, every input to the [reader](reader.py),
the inferred intervals and the withheld predictions. The
[deposited spheres](../../../../reciprocal_seam_v5/preparations.json)
supply wiring and ballots only, release
`20261203-electric-seams-v1`, seed 2026120113.

## 1 · What lets the signal serve as a clock?

Use the electric assignment $(-1,-1,-1,3,0)$ and the positive uniform
orientation of the [ordered preparation](../../README.md).
The fifth component has zero link charge. In the invariant uniform
sector its contribution is a free quadratic generator with matrix

$$
 H_M=Z\otimes T + X\otimes M I.
$$

Here $X,Y,Z$ act on parity and $T$ is the spin transport. The other
components and the field commute with this contribution. The neutral
component therefore keeps the same response when the electric
price changes. This argument would fail for a charged clock or a
moving counter profile.

At the source, swap a single neutral mode with a full or empty
reservoir slot. The controller balances work, occupation and
fermion parity. Trace over the old slot in both preparations.
The difference of the one-body correlations is exactly the
projector on the chosen launch mode, even for an initially
correlated neutral component. Compare the receiving means on
the two batches. Measure the charged deficits on separate matched
releases with the same appointments and no swap. This keeps the
original energy and success bounds on those releases. The timing
comparison needs reproducible delays across the batches.

For local calibration of the four charged components use the
[flat preparation](../MOTION.md#1--how-the-observers-prepare-the-field)
at zero electric price. At the launch home choose one common spin
and parity. Compare an occupied slot in each of the four components
with all four slots empty. Give each component one identical
spectator occupation in both preparations. Elsewhere start at
half filling. Both words are locally neutral, and the change is
even. Take the equal sum over gauge copies as in the flat
preparation. Each component gives the same one-mode difference
as above with its own $M$. The relation of the calibration to
the interacting release uses the field bound below.

## 2a · What the detector records

Average over the two source spins and sum over receiving spins.
Use $P_{b|a}$ for the occupied-minus-empty contrast in receiver
parity $b$ with source parity $a$. Measure the following three
quantities on separate batches.

* $D$ averages the two opposite-$Z$ outcomes, one for each launch sign.
* $S$ is half the mean $Y$ contrast after a $-Z$ launch minus half
  the mean $Y$ contrast after a $+Z$ launch. The $Y$ contrast
  subtracts the negative outcome from the positive one.
* $N$ sums both receiver parities, averaged over both launch signs.

Write $E=(T^2+M^2)^{1/2}$. The spin blocks from sender to receiver of
$\cos(Et)$, $M\sin(Et)/E$ and $T\sin(Et)/E$ are $A,B,C$. The
propagator block is $I A-iX B-iZ C$. With
$(U,V)=\mathrm{Re}\,\mathrm{tr}(U^\dagger V)/2$ the two opposite
launch settings cancel the cross terms involving $C$, giving

$$
 D=(B,B),\quad S=2(A,B),\quad N=(A,A)+(B,B)+(C,C).
$$

Since $\dot B=MA$, the exact identity $\dot D=MS$ holds even at a
remote receiver. At the source $S$ is odd with $\dot S(0)=2M$.
This gives a second reading of the same exchange from local counts.
The [direct check](test_reader.py) evolves both spin and parity
slots with the full matrix at either sign of the preparation.

### Rate order from flips alone

In the [trial](trial.py) one positive tick advances the local
appointment by a constant unknown $h_j\le0.012$ in contact units.
Assume a stationary response at each fixed pair. Advancing only
the emission by one tick shortens the exposure by $h_x$.
Delaying detection by one lengthens it by $h_y$. Sample changes
of 1, 3, ..., 29 ticks on each side of the central appointment.
Reverse the source labels so both trains point towards increasing
exposure. No clock origin passes between observers.

For $b\ge\|T\|^2$ the code checks $2h_j\sqrt{18^2+b}\le1/2$.
All frequencies of a probability in that observer's tick units
are then at most $1/2$. For a single amplitude the sum of absolute
spectral coefficients is at most one by Cauchy-Schwarz on the
spectral projections. Squaring preserves that bound. The four
spin pairs with weight $1/2$ give at most two for $D$. Hence
$|D^{(k)}|\le2(1/2)^k$ in those units.

The [comparison](alignment.py) tries each orientation. In one
orientation put $r=h_{\rm trial}/h_{\rm reference}\in[0,1]$.
For each odd trial shift $j$ from $-13$ to $13$, interpolate
the reference counts at $z=jr$ on all thirty odd nodes $i$.
The Lagrange remainder is at most

$$
 2(1/2)^{30}\left|\prod_i(z-i)\right|/30!.
$$

Add the count error times one plus the sum of absolute interpolation
weights. For a box of candidate ratios centred at $r$ with radius
$w$, the norm $\sqrt D$ moves by at most $a=|j|w/4$ since the
launch evolves with generator norm at most $1/4$ per tick.
Thus add $a(2\sqrt{D_{\rm trial}+\epsilon}+a)$ to compare the
centre with the whole box. Reject only if a comparison fails.
The search returns a cover, keeping unresolved boxes at the work
limit. A constant train leaves both orientations tied.

| Level | A | C | $h_0/h_A$ | $h_C/h_A$ | $h_C/h_0$ direct |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 16 | 12 | 0.826 to 0.831 | 0.720 to 0.727 | 0.857 to 0.906 |
| 2 | 64 | 48 | 0.821 to 0.838 | 0.719 to 0.727 | 0.861 to 0.892 |
| 3 | 256 | 192 | 0.826 to 0.831 | 0.713 to 0.736 | 0.853 to 0.913 |
| 4 | 1,024 | 768 | 0.824 to 0.833 | 0.702 to 0.748 | 0.823 to 0.961 |

These are outward roundings at the coarser precision. Each reverse
orientation is excluded. No kinetic matrix, mixing value or
conversion bit enters this comparison once the short branch is
established.

### How many local ticks separate a launch and a reading?

Use the following steps for the more precise comparison.

1. For a finite train $f$ estimate its slope at the middle. If $L$
   shifts forward by one tick, apply
   $\sum_{k=0}^{K-1}a_k[(L-L^{-1})/(2i)]^{2k+1}$ and multiply by $i$,
   where $a_k=\binom{2k}{k}/(4^k(2k+1))$. This expands
   $\arcsin(\sin\theta)=\theta$ on the short branch.
   With $K=15$ and $u=\sin(1/2)$ the omitted slope of $D$ is at
   most $2a_Ku^{2K+1}/(1-u^2)$. Add the sum of absolute weights
   times the contrast error. Divide by the common $S$ if it
   excludes zero and reverse the emission sign. This recovers
   $Mh_j$ on both clocks. Reject inconsistent signs. Compare
   $h_A/h_0$ and $h_C/h_A$ in sequence, checking their product
   against the withheld $h_C/h_0$. On all levels the product lies
   in 0.872995 to 0.873003 and meets the direct comparison.
2. At each home use positive odd shifts alone on the local $S/2$
   with its odd extension to recover $Mh_j$. Its absolute
   coefficient sum is at most two by the same spin estimate,
   using the cosine and sine kernels. Divide the two charged
   readings at that home. Even at the **coarser** precision all
   twelve weak-to-colour mixing ratios lie in 1.494 to 1.506.
   They test the exchange weights of the selected port law.
3. At 0 use the return totals $N$ after $2,4,\ldots,40$ ticks.
   Fix the unit by the declared mean squared outward coupling
   $J=\sum_{y\ne0}\mathrm{tr}(T_{y0}^\dagger T_{y0})/2$.
   To first order in amplitude, only $Z T$ leaves the home.
   Hence $1-N(t)=Jt^2+O(t^4)$, since the total is even.
   The negative second derivative in tick units is $2Jh_0^2$.
   The [reader](invert.py) obtains it from
   $\arcsin^2 u=\sum_{k\ge1} (2u)^{2k}/(2k^2\binom{2k}k)$
   applied to the same difference operator. Expanding each
   power gives weights on $1-N(2j)$, with $N(0)=1$ exactly.
   Sixteen absolute squares with weight $1/4$ bound the
   coefficient sum by four. Bound the omitted tail by four times
   the first omitted term at $u=\sin(1/2)$ divided by $1-u^2$.
   Take the positive root only for resolved departure.
4. Predict the tick lengths at A and C by the first two comparisons.
   Divide the local slopes by these lengths. The local neutral and
   charged weak estimates must overlap, and each component must
   agree across homes. An [independent conversion bit](../echo.py)
   checks the unit at 0. Its reading never narrows the result.
5. For each crossing, use the three central contrasts and the
   **neutral** mixing interval from 0 to enclose the exposure
   $t\in[0.4,14]$. Divide each surviving interval by the inferred
   tick lengths at the two ends to express it on either clock.
   The windows refer to the same two marked events. No observer
   sets a universal time zero.

For the last step, suppose a delay box has centre $t$ and radius
$w$ and the mixing has centre $m$ and radius $\delta$. Each
contrast is an average of expectations of operators of norm at
most one, with absolute weights summing to one. Changing $M$
costs at most $2(t+w)\delta$ by integrating the generator
difference. At fixed $m$ the double commutator bounds the second
derivative by $4(m^2+b)$. Add
$|f'(t)|w+2(m^2+b)w^2$ to the first error for each contrast $f$.
The [interval search](invert.py) keeps every surviving box and
joins neighbours. A single isolated home without hopping gives
four disconnected delays in the [control](test_reader.py).

The [calculation](emitter.py) uses 144 Chebyshev samples and
compresses only the two source spin columns. On the
[ellipse of radius two](../MOTION.md#predicting-the-withheld-count)
the denominators are bounded away from zero in the tested range
$7\le |M|\le18$, $b\le81$. A factor of 100 covers each scalar
kernel and its slope, including multiplication by $T$. With
$G=3|t|b/(16\sqrt{M^2-b/8})$ the code requires
$800e^G 2^{-144}\le10^{-13}$. Arithmetic allowances in the
readers are numerical. The tests compare the spin counts and
charged motion against separate full matrix calculations.
The bounds do not certify every floating-point operation.

## 2a · What the two charged detectors should see

The examples use tick lengths 0.00937, 0.01131 and 0.00818 at
0, A and C. The three delays are 7.84, 6.37 and 8.17 on
$0\to A$, $A\to C$ and $0\to C$. These are settings of the
[emitter](trial.py). The time reader sees only the declared bounds,
the contact calibration and the reports. Each inferred delay lies
in one interval of width below 0.00036. Neither charged receiving
count enters this inference.

Repeat the [neutral four-slot release](../BALANCED.md) from 0.
Keep the electric price $10^{-5}$ and magnetic price 128, the
positive preparation, both outcomes and all 16,384 ramp gates.
Allow any one common ramp gate in $[0.097,0.103]$, independently
of the local tick lengths. Use the charged mixing intervals from
0 and the recovered exposure in the [forecast](../balanced.py).
The local calibration must include the exchange of the prepared
sector or the model fails this comparison.

| Level | Colour deficit minus weak deficit at A | At C |
| ---: | ---: | ---: |
| 1 | −0.08668 to −0.08613 | 0.00732 to 0.00820 |
| 2 | 0.04241 to 0.04310 | −0.03694 to −0.03629 |
| 3 | −0.12691 to −0.12607 | 0.03861 to 0.03983 |
| 4 | −0.02578 to −0.02423 | 0.00022 to 0.00219 |

The upper bound on weight outside the moving band is 0.001832.
The [two neutral minima](../BALANCED.md) give
$11.99998 < \Delta_4-\tfrac32\Delta_2 < 12.006$ in the chosen
contact units across these four spheres. This is a finite
spectral implication on the declared law. The local pulse
can occupy many lines. The contrast excludes equal deficits
at these appointments and allows a bound object with internal
motion.

### Why the last interval has a sign

At home 768, using the [whole band separation](../MOTION.md#which-part-of-the-signal-is-stable)
gives −0.00174 to 0.00415. The report retains this comparison.
A sharper finite-time argument works at the same prices,
preparation and detector settings.

Write $P$ for the flat subspace, $Q=I-P$, $A=PHP$, $C=QHQ$ and
$V=QHP$ with $\|V\|=\nu$. Let $R\le P$ denote the ideal flat band
and $a$ bound the norm of the initial flat vector outside $R$.
Only the curved part enters the first transition. By the
[face estimate](../MOTION.md#how-much-can-the-filled-sea-gain-from-changing-the-flux)
the spectrum of $C$ lies at least
$d_c=\gamma-\lambda-w$ above $A|_R$. Here $w$ is zero for the
sea or the sum of the four free widths for the removal sector.
Each removed component still costs at least its mixing magnitude
at every connection. Dropping the positive electric operator
on $Q$ therefore gives this bound even when high flat energies
coincide with curved ones.

For the ideal part, the first transition integral has norm at
most $2\nu/d_c$. Indeed, solve $CX-XA|_R=VR$ by integrating
$e^{-sC}VR e^{sA|_R}$ for $s$ from zero to infinity. The product
is bounded by $\nu e^{-s d_c}$. The first integral in real time
is a difference of two unitary translates of $X$. The part
outside $R$ adds at most $a\nu t$.

For $x=\nu t$, direct integration bounds the total amplitude in
$Q$ by $x$ and the difference inside $P$ from free evolution by
$x^2/2$. Integrate the second inequality once more into $Q$ for
the remainder after the first transition. Integrating back into
$P$ gives

$$
 u\le\min(x,2\nu/d_c+ax+x^3/6),\qquad
 v\le\min(x^2/2,2\nu x/d_c+ax^2/2+x^4/24).
$$

A number detector commutes with $P$ and has norm at most two
after centring. Its mean changes by at most $4v+2u^2$. Apply
this separately to both batches using the original ramp bounds
and retain the better of the two electric estimates. The
[direct tests](test_trial.py) include a resonant high flat line.
A [second test](../test_mobile.py) uses a dynamical flux on three
parallel links.

## 2b · What the three observers agree on

The three observers agree on the order of the marked launch and
read events in each trial and on conversion between their tick
counts during these appointments. A changed receiver rate can
break the triangle. A changed weak exchange can separate the
charged and neutral calibration. Both are [tested](test_trial.py).
Multiplying the entire generator by a common factor and dividing
every exposure by it preserves all pilot counts. The contact unit
breaks this ambiguity by convention. The result requires stable
local tick lengths, the parity axes and the additive response to
appointment changes. No independent ruler or gravitational change
of rate follows. Different proper times or hardware delays with
the same effective exposure remain tied.

The report uses twice the stated contrast error around the calculated
mean to cover a measurement within that error and its reading
interval. For separate calibration batches with $n$ independent
trials per raw mean and $m$ such means, a simultaneous bound at
risk $\alpha$ is $\sqrt{\log(2m/\alpha)/(2n)}$ per binary mean.
There are at most four receiver slots per setting. Allow at most
eight times the binary bound for each pilot contrast, including
the full-minus-empty subtraction. For the charged difference of
deficits add sixteen times the bound with the actual retained
counts, since each of four occupation means has range zero to
four. Keep failures in the success ledger. Neither precision
is a claim about a sample already collected.

These readings establish a time comparison in a prepared medium.
They do not yet establish metric proper time, a three-dimensional
dispersion relation, a freely propagating charged species or an
electron mass.

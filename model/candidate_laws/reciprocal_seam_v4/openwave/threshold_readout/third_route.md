# A third charge in the end comparison

**A colour at the tenth holder opens another transfer.** The selected
P line and this line differ by about .000046 radians per sweep, much
closer than the previously selected N and P. Between two actual visits
the earliest transfer through this alternative has the **same normalized
probability .12493104 on three preparations**.

[Readings](third_route.json) · [Calculation](third_route.py) ·
[Checks](test_third_route.py) · [First stops](first_open.md)

Use the [same ten](matched_return.md) from 1557806147 to 1557806862,
Level 202 radius 7,904, release `20261203-electric-seams-v1`,
manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
These are new simulations on prepared copies. Start before A and retain
the four continuing counts ABCD, all electric prices and writes, zero
exterior and parked faces. Positions 7,8,9 are 1557806851, 1557806850,
1557806862. Position 9 holds an upper U on N, a lower L on P, or a
positive colour C on the third sector M. The corresponding net charges
of the first nine are 0, +1 and −1/3. The ten remain neutral.

## A frequency seen from both sides

Hold exchange 8 throughout. Keep the N reference and both P lines of
[the two-port comparison](charged_ports.md). Choose one M line by
shifted inverse iteration near the N angle minus .00132991629. That
choice followed an exploratory spectrum calculation. The replay checks
its one-sweep eigenvector residual below 10⁻¹². It needs no assertion
that this is the first or the lightest line.

For each earlier line r supply an equal coherent combination with this
same M ray t. Choose its relative phase so ⟨Sr,t⟩ is positive for the
end exchange S. At stops 0 and 4 report both exchange signs on the
unordered pair C with the starting companion. All other answers score
zero. Repeat with phase −i on t. The two differences, plus sign minus
minus sign, in that order give the real and imaginary parts of

    Z(j) = ⟨Sr,t⟩ exp[−ij(q_M−q_r)]

at j=0,1 sweeps. In the code, summing over just one order of the
unordered pair contributes |a±b|²/2 for the two incoming amplitudes,
because the other order contributes equally. Keep every attempt.
The receipt gives billionths by launch, stop, quadrature and sign.

* The N to M comparison gives −.00132992. The earlier N to P
  [signed frequencies](charged_ports.json) give −.00137584 and
  +.01276075. Subtracting predicts the two P to M differences
  **+.00004592 and −.01409066**, without calibrating the P to M
  comparison. Direct measurements give +.00004594 and −.01409074.
  The first starts on the P line closest to N, **not** the P line of
  least duration. Only angle differences modulo 2π are determined.
* A single real contrast with the chosen alignment is even in the
  angle. Resolving its sign requires the calibrated second quadrature.
  A flux-only history with exchange 8 held cannot detect this beat.
  Applying exp(i u F₈/3), u=−.0001, after the sweep changes the P to M
  angles by 4u/3, reversing the small sign. It leaves the internal
  within-sector records unchanged. This is a supplied boundary control.
* With absolute error 10⁻⁹ per sign probability including rounding, a
  complex score costs 2√2 times that, twice as much in the older split
  readout. The magnitudes exceed .007 and .0026 respectively. Adding
  arcsine bounds for the six endpoint phases costs below .000006.
  This is conditional on the coherent references and phase settings.

The earlier [first-line ranking](sector_clock.md#which-lines-enter)
still holds for its UL detector. On the very same N launch a detector
admitting UC has a visible angle of smaller absolute value. The first
nine change charge by −1/3 on N to M and by −4/3 on P to M. The latter
is a different comparison from an N launch. For the two-sign experiment
there, replace the final UL test by UC or LC and phase the positive
companion by −i for the second quadrature. The same sign-product identity
gives a spectral contribution |Z(0)|² from t, respectively .00005353,
.00081799 and .00010520. These are predictions for launching r alone.
The short two-line records establish a nonzero overlap, without resolving
the full spectrum of the one-line experiment.

## The first mediated term of the action

Now release all contacts on every sweep Uₐ, including link 8 at C.
Write M also for the projection on a positive companion, P and N for
the other sectors, and J=I−M. Eliminating M from I−sUₐ gives on J

    D(s)=I−s J Uₐ J−s² J Uₐ M (I−s M Uₐ M)⁻¹ M Uₐ J,    |s|<1.

This is an exact causal equation for the remaining amplitudes. The
charged line above belongs to the **held** sweep. It need not be a
pole of this open-channel term.

Launch N or one P line alone. Ask if the companion is positive at
count 4 and, at count 8, if it is the opposite non-colour stock.
The joint yes rate measures the squared norm of the first mediated
coefficient between the opposite sectors. At 4 the two answers cannot
coincide. At 8 every successful route has exactly three required swaps.
For N these take (L,C,U) to (U,C,L) through contacts 8,7,8, writing the
first crossing just before the middle one as explained below. Reverse
U and L for P.

The input at position 7 matters **just before the second B**. To
measure availability on fresh copies hold exchange 8 in the first
sweep and read 8 positive and 7 carrying the target stock at count 5.
The first crossing commutes past D and A as regards these probabilities.
Those visits have no exchange touching 8 or 9, and swapping them
changes only the field on 8. After the required middle crossing, the
other active links cannot change the two terminal labels. Thus each
allowed input is carried isometrically apart from three scalar amplitudes.
No reading at 7 is made in the transfer trial.

For an absolute change j of a squared electric reading put

    p(j) = [g sin(h)/h]²,   h²=g²+(jχ/2)²,   g=π/4.

The [earlier N opening](matched_return.json) measures p(9). Use the
supplied branch 0≤χ≤.1, where each relevant p decreases. The end cut
reads 0, −1 or 3 in thirds. During the inner crossing the next cut
reads −1 or 2. Thus the probability divided by availability is
p(1)p(3)p(8) for all three launches.

| Launch | Availability | Joint yes | All routes, no intermediate mark |
|---|---:|---:|---:|
| N | .143776 | .017962 | .037769 |
| P closest to N | .141169 | .017636 | .152596 |
| P lowest duration | .187439 | .023417 | .068793 |

Tripling the electric coefficient on link 7 only during the second B
changes the middle factor to p(9) and the ratio to .12486398. With
absolute errors 10⁻⁸ per raw probability including the opening, the
[interval test](test_third_route.py) separates [.1249308,.1249312]
from [.1248636,.1248643].

On separate copies apply phase h to M at 4 without recording the answer.
The final frequency is ‖other+h·via‖², including interference. The
sum of the two marked rates is the mean over opposite phases. Half the
differences at ±1 and ±i give the cosine and sine coefficients. They
predict the held phase π/3 within 2×10⁻¹¹ in replay. Even at 10⁻⁸ error
per rate the comparison costs below 5×10⁻⁸. The marked alternative
misses by over .00007 for every launch.

At count 4 with the end active, the positive companion frequencies are
.390204, .331067 and .456424 on the three launches. They vanish if
the end stays held. This is transport of charge across the last cut
under released visits, distinct from a relative phase during the hold.
It does not by itself identify a coherent body moving intact.
The equal normalized transfer is a fixed interaction on that route.
Neither comparison selects a free charged mass, a running coupling
onset or a naturally occurring catalogue particle.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
python -B -m "$p.third_route"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_third_route"
~~~

# Which observer pays for the transferred charge?

## One electric crossing

A opens one lower, prepares the [two common flags](CHARTS.md)
and retains only the bridge comparison. B enables all three
contacts. Both keep the same chart convention. The coherent
branch joining them transports the whole address. A and B
keep opposite copies of the initial and final electric flux,
the release identifier and the receiver count. A lower leaving
A raises the outward reading there by three in thirds. B's
change is −3. The outside balance stays fixed.

On the first and second locations the implementation uses
the [actual cable](../../dynamics.py) with initial f. At the
two locations its field prices are f²/108 and (f+3)²/108.
The apparatus adds the bridge at A and the full comparison at
B. The [meter](meter.py) propagates both words with all sixty
addresses. The cable is the only exchange between locations.
This joint action with simultaneous internal comparisons is
a declared extension. The ordinary isolated delivery is a
separate control.

Let m be the unknown excess of the prepared line above the
parked circuits. On its common column the Hamiltonian after
dropping the initial field price is

    [  g     −g   ]       d = (6f+9)/108.
    [ −g  g+d+m   ]

On opening the switch A supplies g. Read the success
probability p. On fresh copies compare the two ends before
disconnection and let z be the sum probability, including
all addresses. The signed swap is 2z−1. Disconnecting costs
−g(1−(2z−1)). The net supply g(2z−1) therefore pays for
the mean field change pd and the mean internal change.
The conditional reading, including the cost of failures, is

    m = g(2z−1)/p − d.

The identity for the mean holds even for a spread of prices.
Interpreting the conditional mean as the single line uses the
preparation bound. If both ends enable all contacts there is
no internal increment. A nominal fixed voltage alone would
miss the signed switch term.

## Reverse the bias and the occupied rail

A neutral upper and a vacancy on a zero-field link give
exchange probability sin²g at one count and certain exchange
at two. Use the first rising branch. A separate lower held
coherently at either end of a parked link with f = 0 gives
sum probability (1+cos(12d))/2 after twelve counts. Use
0 < 12d < π for this calibration. The two measured intervals
are .78380 to .78672 for g and .08304 to .08363 for d.

There is also a reading independent of that electric
calibration. Set f = 0 and f = −3 on separate launches.
The terminal squares are interchanged, so d changes sign.
Take the half-sum of g(2z−1)/p to eliminate the electric
term and the half-difference to recover it. The
[algebra](Reading.lean) only requires the opposed increments.

| Initial f | Arrival at count two | Sum port | Net switch work |
| ---: | ---: | ---: | ---: |
| 0 | .941790 | .729829 | .361015 |
| −3 | .981113 | .635326 | .212570 |

For withdrawal use a filled negative rail with one vacancy
in its reference bank. Each internal generator −M on a full
bank acts on the vacancy by Mᵀ after subtracting the full-bank
energy. This follows by removing the occupied column in the
determinant action. The moving vacancy carries the conjugate
column and has positive charge relative to the reference.
The cable is oriented along the opposite moving lower.
Choose the relative sign of the two vacancy slots so their
exchange has the same negative off-diagonal entry. This is
the one-vacancy restriction with all other occupations held.
The [occupied implementation](../turn_pairs/OCCUPATION.md)
assumes the controlled sorting and reverse electric routes.
The meter simulates the reduced contact. No extra microscopic
creation of charged stock enters the transfer.

The two biases recover the positive field price between
.08038 and .08637 on addition and .08009 and .08608 on
withdrawal. Both contain 1/12. The internal readings appear
in the [comparison table](README.md). A control adds 1/36
per occupied lower on the guide, leaving the store fixed.
The single readings become .327773 and .272218. The pair
cost and the motion beat at fixed inventory do not change.
A shift applied to every stock of that species on both guide
and reference cancels everywhere at fixed inventory. The
reported cost is relative to the bridge setting.

## A phase comparison and two biases withheld from the fit

On a fresh input compare the full release with the parked
circuits for the same number t of receiver counts. The two
combination settings give (1+cos(tm))/2 and (1+sin(tm))/2.
The phase reader encloses each measured pair in a disk,
takes its two tangent directions and intersects the allowed
windings. The initial interval [0,π] follows from the
maximum two-edge price 4g on the common bridge input.
Require a unique intersection at each of 1, 16, 256 and
4096 counts. The measured interval is .29999438 to
.29999640. The timing reader takes neither the five-cycle
cosine nor either electric work estimate as input.

For j internal increments the predicted arrival at t is

    ω² = g² + (d+jm)²/4,      p = (g/ω)² sin²(tω).

Use j = 0 with both ends alike, j = 1 for transfer and
j = 2 for promotion. At t = 12 the [separate replay](sites.py)
builds the generator by summing individual contact terms.
It uses no inferred prices. The two apparatus settings
are held out of the calibration and time fit. They are
internal consistency tests on one law.

| Initial f | Increments | Forecast | Arrival | Simulated hits |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | .00030 to .00277 | .001341 | 2624 |
| 1 | 1 | .10349 to .12657 | .115701 | 231225 |
| 1 | 2 | .55717 to .58612 | .572770 | 1145192 |
| −2 | 0 | 0 to .00032 | .0000022 | 2 |
| −2 | 1 | .01423 to .02355 | .019033 | 38305 |
| −2 | 2 | .27022 to .29984 | .286308 | 571564 |

For promotion park the spatial shifts. On the lower rail
start full and on the upper rail empty. The contact permits
one transfer or its reverse. Write o for the initial word
and v = x ⊗ x̄ for the excitation and vacancy prepared from
the same x. The latch uses g times the outer product of
o−v with itself. All 3600 pair columns evolve with
M ⊗ I + I ⊗ Mᵀ. The field pays its own price in either
inventory. This is a mode-selective converter. Its port and
its one-transfer limit are supplied. Undo from v gives
the same probability within 10⁻⁹. At f = 1 the mean work
.423208 divides into .079551 for the field and .343657 for
the pair. The two single transfers give the independent
interpretation of this pair cost.

## What does a neutral partner resolve?

D and E exchange a lower and an upper for one count, hold
for four, then repeat the pulse. Only D enables its chart
during the hold. The link starts at zero and pays throughout.
The material changes without moving the chart register.
Since M₄ = M₅ the chart factors out exactly, giving the
[bare two-pulse probability](controls.py) .952498. This
differs from both [charge-controlled alternatives](../electric_frame/METERS.md).
The alternatives use different internal comparisons and have
no common empirical verdict. The degeneracy here follows from
the use of Z alone. The field still distinguishes their charges.

## Counting and resolution

Use two million simulated trials per setting. The two
calibrations, eight work proportions, eight quadratures
and six withheld rates use a common 99% Hoeffding allowance
√(log(48/.01)/(2n)) + 10⁻⁸. Propagate endpoints and take
the intersection of the sine and sine-squared Lipschitz
bounds for the forecast. Compare a withheld count with the
forecast enlarged by its own allowance. The input preparation
error stays bounded under a unitary wait. For the latch,
changing x to the exact column changes v by at most twice
the input vector error. The generator difference is at most
2√2 g times that change. Even over twelve counts the resulting
probability allowance fits inside 10⁻⁸. These estimates
exclude systematic error of the model and physical detectors.

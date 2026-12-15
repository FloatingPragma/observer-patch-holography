# Which observer comparisons test the inference?

The simulator draws independent counts from the complete finite
probabilities. Each observer counts exposures after the agreed
release and reports the setting and terminal result. One exposure
is the declared duration of one generator application. Matched
local counts, coherent storage, the phase settings and clock
stability for the longest wait are supplied. A scheduler index
alone supplies no duration. A phase unit is six v4 work units.
The comparisons establish no conversion to laboratory units.

## Change the tips on the three-receiver guide

The [forecast](forecast.py) takes g from neutral arrivals and the
unit field price from a [colour on a separate contact](../open_guide/balance.py).
The colour measures one ninth of the tip increment at f = 0.
The two calibration families use binomial inversion at .01
family risk each. No charged rest measurement enters.

Start with full B contacts, then repeat with R's accepted lower
at the first A home. A successful strict outcome has probability
one half and that home starts vacant. Number contacts A₀,B₀,A₁,B₁,A₂
from zero. A set bit in the integer mask connects the matching
tip supply. Use both f = 0 and f = −1, all 32 masks and counts
1, 7, 23, 71 and 256. The one-body prediction sums probabilities
of the originally occupied columns. The [replay](receivers.py)
evolves all 210 blank and 252 loaded words and reads each of the
ten seat occupations. It includes every occupied background column.

For half-widths u and v of the calibrated g and zero-field tip
cost, the generator error is at most 4u+v. The contact norm
contributes 2u, the incidence matrix contributes at most 2u
and the variable tip coefficient has magnitude at most one.
Unitary variation gives probability error at most 2t(4u+v)
plus an arithmetic allowance of 10⁻⁸. Four million trials per
reading give .001326 sampling allowance across 6,400 rates.
The maximum difference of calculated probabilities is .0000152.

For no supplies, only A, only B or both, the independent
[donor clock](../open_guide/READINGS.md) uses a binomial delay
of 320 choices. The two A tip settings agree within each
experiment. The remote contacts cancel on the uniform line.
At zero tip cost the other low frequencies have absolute
value at least g. Changing either type costs at most 1/12 in
operator norm. Thus the moving frequencies exceed .70 in
magnitude and stay below π. Their total contribution through
the delay filter is bounded by cos(.35)³²⁰. The added 10⁻⁶
rate allowance covers this leakage and numerical error. Each
of the eight price intervals agrees with the forecast.

## Resolve two nearby lines on two A receivers

On each bridge give the two signed comparisons opposite phases
from 509 colour holds. This count was chosen to give a weak
coupling near a quarter turn modulo π. The [neutral check](kinetic_plan.py)
measures the hopping rate v = g |cos θ| by arrivals on a separate
neutral pair. The colour and neutral calibration puts θ between
3π/2 and 2π. Refine the resulting interval for v using the
measured cos(2vt) = 1−2P(arrival) at counts 1024, 4096, 32768,
262144 and 2097152. Each step requires a single monotone branch.
Binomial inversion gives .01 family risk on these five banks.
The incidence column has norm √2, so k = √2 v.

R prepares the lower contact line with the [72 comparisons](../native_pairs/visit.py)
on the first A, or the equal two-seat input on a fully paid A.
The filtered input has energy spread below 10⁻⁹ and separation
at least 2g from the other line. A pair of signed rotations
and their inverses around a balanced split prepare the equal
or opposed input. On the [direct word replay](kinetic.py) the
offered orbital is checked against those rotations.

R splits delivery against storage. Denote the two evolved
normalized words by X (blank) and Y (added) and the insertion
at the tested orbital by C. The four return settings s give

    [2 − ‖CX‖² + ‖C†Y‖²]/4 + Re(s ⟨CX,Y⟩)/2.

This includes both occupied and empty outcomes. Subtract opposite
settings to measure the conjugate of the complex return. The
[occupied-product identity](../open_guide/READINGS.md) reduces
it to a one-body return. No eigenvalue is supplied to R.

For the opposed input the contact line at m has at k = 0 a
separation above .013 from every other eigenvalue on the
single-line trials. This follows from the minimum nonzero
unpaid tip increment 1/36, the calibrated g and the contact
root. At least one type is unpaid in these trials. The coupling
norm k is below .0007, so all unwanted frequencies remain
farther than .012 from m. On the ideal initial vector the norm
of (H−mI) applied to it is k. Summing squared deviations with
their spectral weights therefore bounds unwanted weight by
(.0007/.012)². A weight w can change a unit return by at most
2w. The additional weight allowance 10⁻⁹ covers preparation.
For the uniform input only the preparation bound enters.

Use eight million simulated accepted trials for each setting.
On waits 1 through 8⁷ in powers of eight, apply the
[phase interval](../native_pairs/clocks.py) to the signed
components, starting in (−π/2,π/2). Each rate has error
ε = √(log(2K/.01)/(2n)) + 10⁻⁷ for K simultaneous rates
and n trials. A difference has error 2ε. Include twice the
unwanted weight, require a resolved modulus and reject multiple
windings. This uses the isolated line near m. Its absolute value
is below π/2 throughout the tested range.

When both types are paid, m = 0 and the opposed input has
equal weights on ±k. The measured real component agrees with
cos(kt) within twice the rate error plus t times the half-width
of k. The imaginary component agrees with zero. A single-line
clock fails this control.

## Predict B's own hold

The [inverse experiment](remote_plan.py) uses eleven separate
preparations on the same short geometry. At A use f = 0 or −1
with unpaid tips, or f = 0 with paid tips. Cross these with
unpaid B settings 1, 2 and 3. Two controls pair unpaid A with
a paid B at 1 and 3. The settings generate the simulated
detector banks. The inversion sees only the two measured lines,
g and k. Its denominators exclude zero on every test.

B uses fresh copies. Move one lower from B into A₀. The remaining
B lower is split between home and tip while the same A₀ home
remains occupied. Turn exchange off. The difference between
the two B field prices is −b. Opposite and quarter-turn settings
recover the cosine and sine of bt. The [hold](remote.py) uses
the ordinary charged arm and the supply's full electric price,
and separately checks the difference on both complete words.

| B setting | Supply | R prediction at unpaid A field 0 | Local B reading |
| ---: | --- | ---: | ---: |
| 1 | absent | .13845 to .13931 | .138888887 to .138888891 |
| 2 | absent | .19374 to .19509 | .194444443 to .194444446 |
| 3 | absent | .24904 to .25099 | .249999998 to .250000002 |
| 1 | present | −.000175 to .000175 | Within .000000002 of zero |

All eleven local intervals fall inside the corresponding
predictions. The inverse requires a common rate convention and transfer of the
neutral calibration. Each detector family uses .01 family risk
for its stated number of simultaneous rates. These risks add
when combining families. Numerical allowances are checked on
the finite replays and carry no claim of verified floating-point
arithmetic or measured laboratory stability.

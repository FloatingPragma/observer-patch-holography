# What changes when the charge can excite the field?

**At credit .2135 the original source can buy the charge
with every field occupation allowed. Keeping only the
placement minima forces a refusal.** This holds for
all three electric references and both parks at π/4.
It tests the work contribution of the excited field
on the [same preparations](README.md).

[Fixed tests](FIELD_PLAN.md) · [Trial](cloud.py) ·
[Replay](experiment.py) · [Small oscillator](test_ports.py)

## Compare one price on the two instruments

Use the [work reference](../return_field/BOUNDS.md),
without the seven-site increment. Use W for its static
price and N for occupation. Retain the full hopping
operator T with transported differences, H = W+N+T.
Write P for the placement minima. The comparison
generator PHP on P includes the vacuum amplitudes
exp(−‖α‖²/2) for the hops. It restricts motion to this
subspace. Cancelling each transverse write would set
these factors to one, a different experiment.

| Reference | Full minimum below | Compressed minimum above | Original success above at .2135 |
| --- | ---: | ---: | ---: |
| Active holders | .212987 | .214872 | .0109 |
| Active contacts | .212791 | .214676 | .0166 |
| Pulse volume | .211935 | .213802 | .0434 |

The common .2135 test was chosen from these intervals.
For the three fixed credits the original vacuum trial
has success above .025 at .214 for every reference.
At that credit the compressed comparison excludes
acceptance for holders and contacts. Its volume bound
is inconclusive. At .212 the full volume reference gives
success above .00028 and all compressed tests refuse.
At .210 all compressed tests refuse and this calculation
gives no positive full success bound. The common full
floor .18694 is the [excited complement bound](../return_field/BOUNDS.md).

On each of the six settings make 600 independent
attempts at .2135. The probability that any setting
gives no success is at most 6(1−.0109)⁶⁰⁰ < .009.
A single acceptance contradicts the compressed model.
This assumes exact switches and counts every refusal.
The bound is prospective.

## How can the same input reach a cheaper line?

Let v be the unit vacuum trial from the equal-holder
[comparison](../return_field/comparison.py).
Use a second column c = (I−P)Tv, with length s, and
w = c/s. These are preparation calculations on the
full-rate nominal rotations. In the span of v,w the
off-diagonal matrix element of H is s since W is
diagonal in the placements and Nv vanishes. At half
rate it is s/2. For diagonal means a and b the trial
(v+rw)/√(1+r²) costs

    a + [2rs + r²(b−a)]/(1+r²).

Use r = −2s/(b−a+√((b−a)²+4s²)) from the equal-holder
reference at full rate. Reuse that real number everywhere.
The calculation gives s = .06991991 and r = −.03455127.
The occupation and hopping prices on w are .97532500
and 1.12114590. A small negative admixture reduces
the mean even though that column alone costs more.

At each address w uses at most three incoming coherent
writes and a vacuum subtraction. For mode columns x,y
with real displacements the overlap is exp(−‖x−y‖²/2).
Insertion of N multiplies this by Σₘ θₘ xₘ yₘ. These
identities follow by summing the exponential series for
each occupation number. For a hop add its signed write
to the incoming column before taking the overlap, with
the spin and memory turn on its coefficient. Thus every
mode and all occupations contribute without a Fock
cutoff. A separate three-link calculation checks the
column and its bill with a finite oscillator.

For each reference use the midpoint of the two-park
envelope, allow its maximum half-width and .0002 for
the controller and volume ambiguity. Add .00006 for
the direction uncertainty, half at half rate. These
are operator allowances for the fixed trial. The trial
need not be the optimal column of the uncertain operator.
For PHP propose a lower endpoint .00001 below its
numerical lowest price at that reference. Use the
[separate factor check](../joined/FIELD.md) with
.000005 margin and deduct the same allowances.

Let U be the upper trial bill, L the full spectral
floor and h the available credit. For the mixture the
accepted weight is at least p = max(0,(h−U)/(h−L)).
If A is the affordable spectral projector, the triangle
inequality gives

    ‖A v‖ ≥ max(0,√(p(1+r²))−|r|).

The table uses its square. An observer can therefore
test the gap using the original vacuum preparation
alone. The mixed column supplies a bound without a
requirement to synthesize its excited component.

## What fails at half rate?

| Reference | Frozen upper | Compressed lower | Separate upper |
| --- | ---: | ---: | ---: |
| Active holders | .177038 | .175997 | .175725 |
| Active contacts | .176843 | .175789 | .175516 |
| Pulse volume | .175986 | .174863 | .174586 |

The full-rate trial cannot separate these prices.
In a separate calculation choose the vacuum column
at the actual half rate for each reference, recompute
its excited response using the full T and retain the
same r. The separate intervals distinguish each
comparison by more than .00027. The references need
different credits. This last result depends on the
changed trial and gives no such separation for the
frozen source.

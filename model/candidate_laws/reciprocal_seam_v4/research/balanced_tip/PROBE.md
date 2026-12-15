# Does the colour disturb the charge it measures?

**It depends where the colour stops.** On the left end a colour
can cross the tip and stop at R without changing any guide
comparison. Going two links farther reduces the recorded excess
from about .993 to .654. A separate colour crossing the outer
boundary after release resolves the signed charge.

## A colour moves during release

For this test use the [balanced guide](README.md) at zero bias.
Add a donor D and a vacant receiver P on the left end, in order
D,H,T,Q,R,S,P. D holds a colour. The first field is one and
the last is zero. Keep the corresponding exterior fixed.
[Exchange the end labels](driver.py) on D through R by adjacent
swaps outward and back, restoring the interior labels. To change
the tip with R occupied exchange Q and S through R and restore
the colour. The path names the permutation in each joint term.
Use the simultaneous positive generator g(I−swap) for the colour
and the signed guide release for the stocks.

Either tip occupancy gives the same cost for D to R. The first
field falls from one to zero. The next three readings each fall
by one and their initial sum is zero. The total change is two
squared field units. The two permutations give the same records
in either order. The [path check](driver.py) runs the ordinary
[v4 sector](../../dynamics.py) on seven holders. The net field
write on each traversed link depends only on the two end labels.
Indeed every interior label returns and each link separates a
fixed cut. This also covers a different occupancy at H.

Write z for the price of one squared field unit. On the joint
word basis the generator up to a common scalar is

    I ⊗ H_guide + [[0, −g], [−g, 2z]] ⊗ I.

The two summands commute. The guide comparison with its records
recombined has the original statistics. The colour detector
has probability (g sin(rt)/r)² with r² = g²+z². The unitary
factors for all inputs. Independence of the two outcomes uses
the product preparation. [Tests](test_balance.py) compare the
full generators and all six joint outcomes on both preparations.

| Colour booking | Loaded arrival of colour at 308 | Excess at far left |
| --- | ---: | ---: |
| Stop at R | .000281 | .992408 to .994516 |
| Continue to P | .349760 | .652761 to .654869 |
| Stop at R with a sign on an occupied tip | .665655 | .293956 to .296064 |

Continuing to P changes the two electric increments to −2 and
4. In the last control only the sign of the colour exchange
changes with tip occupancy. The electric prices stay equal.
Commuting electric prices alone cannot protect the guide.

At counts 1, 2, 73, 307 and 308 the two colour banks agree with
the [prediction](plan.py) from a neutral release and a separate
colour calibration. The longer path misses three counts and the
signed control misses all five. For calibration half-widths u,v
on g,z allow 2t(u+v)+10⁻⁸ by unitary variation after centring.
Draw N = 64 million joint outcomes per setting. Allow
ε = √(log(72/.01)/(2N))+10⁻⁸ on the 30 colour rates and the six
terminal means divided by two. Allow 4ε on the far difference.

## A colour weighs the excess after release

Use fresh copies of the six changing biases at R. At the scheduled
stop hold the exchanges and all supply positions. On each end
the home H faces an adjacent relay X with three held colours in
series. Split the first colour between its place C and a spare
vacancy D adjacent to H. Exchange C and D through X,H and restore
both interior labels. Recombine both field copies with a quarter
turn after a hold. The guide movements stay off throughout this
[measurement](charge.py). This uses a separate booking from the
moving colour test.

Let F be the cut reading from H toward X. Along C,X,H,D the
fields are (3,−F,0). The transferred branch gives (2,−F−1,−1).
All other links keep their readings. Its price difference in
phase units is z(2F−3). Thus an increase of one in the outward
flux changes the price by 2z. The [scalar identities](Reading.lean)
include the return cost at the two ends of the route.

The detector sees a mixture of phases. Taking the inverse sine
of a mean could bias the answer. Instead set x = 4z(2F−3).
At holds 4j for j from 1 through 6 the plus probability is
(1+E[sin(jx)])/2. Use the same signed linear combination for
every booking, with m = 6,

    wⱼ = 2(−1)^(j+1) binom(2m,m−j) / (j binom(2m,m))
    S(x) = Σ wⱼ sin(jx).

By expanding the power in complex exponentials,
1−S′(x) = (2 sin(x/2))^(2m)/binom(2m,m). Integrate from zero.
For |x| ≤ L = .64 the error on each mean is at most
L^(2m+1)/((2m+1) binom(2m,m)), below .000000252. The replay
checks the range on all admitted field records. Outside this
range the reader needs another calibration.

Subtract blank from loaded. Divide by the analogous comparison
at F = 1 against F = 0 on an empty reference home. This
calibration supplies one positive colour of outward flux.
The ratio measures the change in mean outward flux. The
exterior and the accessory inventory are fixed between trials,
so summing the charge balances inside that cut leaves exactly
the terminal charge difference. The reader receives only the
six sign banks per arm and the reference. Occupation and work
enter the two subsequent ratios separately.

| Receiver | Mean charge change in colour units | Work per unit of charge magnitude |
| --- | ---: | ---: |
| Left | −3.000771 to −2.958426 | .013236 to .013828 |
| Right | 2.956733 to 2.999059 | .013229 to .013821 |

Each setting draws N = 2²⁹ independent binary outcomes in one
binomial draw. For the three differences allow twice the bias
bound plus 2√(log(6/.01) Σwⱼ²/N)+10⁻⁸. Require a positive
reference interval. Propagate all endpoints through the ratios.
Each calibration and count family uses .01 risk. Add the risks
when combining them. All counts here are simulated.

The exterior probe is sensitive to charge in a frozen terminal.
It does not fix a universal energy per stock. Adding a common
price on the conserved total shifts both arms equally. A separate
source comparison must fix the energy reference for an absolute
rest claim.

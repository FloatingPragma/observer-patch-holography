# How do the observers weigh one addition?

## A store that pays the price

Prepare the [filled reference](OCCUPATION.md). At zero pitch A
can deliver a lower to the first rail, receive one from the
second or transfer one between rails. The last action makes a
neutral pair of excess and vacancy. Couple to the address
column selected by the [finite turn filter](../charged_words/SPIN.md)
in all three cases. Its yield .000245408 is separate from the
acceptance of the supply. Use a matched external slot with zero
internal comparison price. The background work of that slot is
a calibration choice.

B prepares a high record with a colour displaced by n links
and a low record with no displacement. A colour carries +1 in
thirds. Each forward crossing from zero leaves 1 on one face
in absolute value and its opposite on the other. The difference
in squared field prices is d = n/108. A one-link comparison
against idle for 128 matched intervals gives sum probability
(1+cos(128/108))/2. The reader inverts it on the branch with
phase between zero and π. The original flux records and rate
bound fix the branch. A separate resonant neutral transfer for
32 intervals gives sin²(32b) for the supply gain b = g/64.
That gain and the exposure are apparatus choices. The battery
does not use a charge mass or a transition energy to set a
range.

The [joint contact](store.py) couples the high input to the
normalized target column v in the low space with amplitude b.
All low modes evolve with the address generator, including any
off-target components. For the hole use the negative transpose
of the second-rail block. For promotion use their sum on the
two inputs. The pair calculation groups equal vertex eigenvalues
in the two factors, with weights from the prepared columns. An
[occupied check](balance.py) independently keeps two spins on
each rail and a parking slot and prices the three moves on the
corresponding complete subsets.

After 128 intervals read low probability p. On fresh copies
resolve the sum and difference between high and the low target.
Let their probabilities be a and b₋. Keep all other outputs.
The initial coupling mean is zero, the terminal mean is
b(a−b₋). If E is the conditional low mean, conservation gives

    d = (1−p)d + pE + b(a−b₋),
    E = d + b(b₋−a)/p.

The second term in E pays for switching off per successful
transfer. This identity includes failures. It does not assume
perfect resonance or replace a broad target by a sharp line.

Scan every n from 0 through 64 with 2,000 simulated trials per
setting. Choose the most frequent low result and use fresh banks
for the price. Addition and withdrawal both select 16. The
battery pays .14814815 when it changes flag. The success
probability is .99433357 and the reverse experiment returns
with the same probability to the displayed precision. In the
[independent occupied calculation](balance.py) the guide gains
.14914775 in the mean, the battery loses .14730868 and the
coupling changes by −.00183907. The sum vanishes to within
10⁻¹¹. The battery payment alone lies outside the interval on
the [single-charge estimate](README.md). The promotion selects
32 with probability .97748175 of success and a mean switch
price of .00361581.

In a control add 1/36 to the guide energy of each occupied
lower and leave the external slot unchanged. The addition
selects 19, the hole selects 13. The readings become .17748
to .17848 and .12200 to .12271. The promotion and every
frequency difference at fixed charge are unchanged. A common
shift applied to both guide and store would also cancel from
each transfer at fixed total inventory. The equality between
the motion estimate and each single-charge cost tests the
chosen relative calibration. The neutral price cannot select
it on its own.

## Motion without an energy reference

Use the zero-pitch input and a different pattern p. Attempt a
transfer from A into their equal sum on the first rail with
the same spatial column on both. Retain the outcome and the
refusal. The occupied reference blocks the negative components.
Write sₚ = (1+m/E(p))/2 for the fraction of the bare moving
port in the positive subspace. This follows by applying
(I+h/E)/2 to the light input in the [two-rail law](LAW.md).
The zero input lies entirely in the positive space. The
transfer succeeds with probability (1+sₚ)/2.

After t matched intervals recombine the same two first-rail
ports with relative phases 1, −1, −i and i on separate copies.
The reference contributes (1−sₚ)/2 to each occupation. The
extra lower contributes the squared overlap with the normalized
positive projection of the launch. The first occupation is

    1 − sₚ(1−cos(tΔ))/(1+sₚ),      Δ = E(p)−m.

The differences of the first and second, then third and fourth,
give (cos(tΔ), sin(tΔ)) times 2sₚ/(1+sₚ). At count one the
calibrated branch is (0,π). The [reader](motion.py) intersects
it with every allowed winding at 128 and rejects ambiguity.
For an absolute probability error ε a disk of radius 2√2 ε
covers the two measured differences. Use the tangent angle of
this disk to enclose the phase.

Use p = (π/2,0,0) and (π,π,0). Their κ values are i = 2 and
j = 16. Call the respective measured differences a and b. The
two equations a²+2ma = s i and b²+2mb = s j give

    m = (i b² − j a²)/(2(j a − i b)),
    s = (a²+2ma)/i.

Both signs and the denominator must be resolved. This uses
neither the plate price nor the predicted g(1−cos(π/5)).
It uses the form of the dispersion and calibrated increments
between addresses. The simulated clocks give .249435 to
.249514 and .907836 to .907924. The squared speed coefficient
lies between .0684818 and .0685915. The inverse curvature m/s
is the quoted inertia. Removing the directional flags from the
motion preserves the stationary price while moving the first
absolute line from .39947 to below .31.

## Does the spin detector point the right way?

In the basis of the two prepared spin columns the three
half-turn flags are −σ_z, σ_y and σ_x. The port on the second
rail receives B† from the first. Its spin direction is
proportional to (uI−iK) acting on the first input column. This
distinction is measurable. For p = (π/2,π/2,0) the two entries
are proportional to (2+i,1). The plus spin port takes 5/6 of
this component. Using B instead gives 1/6 and predicts .67823
where the forward detector reads .93565. The reversed pattern
actually gives .67823. This two-axis check diagnoses the sign.
It is excluded from the held-out evidence.

The separate test fixes p = (−π/2,π/2,π/2) and count 11. The
[forecast](motion.py) uses the fitted m and s above and the
specified spin flags. The spin entries are proportional to
(3−i,1−i). Their plus fraction is 5/6. Reversing p gives
(3+i,−1+i) with plus fraction 1/3. The second-rail reference
gives sₚ and the added lower contributes 1−sₚ times the
corresponding fraction. The [site replay](sites.py) uses
120-address permutations at 64 positions, explicit shifts in
both senses and a projection of their images onto eight prepared
columns. The norm outside those columns is below 5 × 10⁻¹¹.
It evolves the columns and measures occupations after adjoining
the extra input to the filled columns by orthogonalization.
It takes no rest energy, fitted spin fraction or frequency
from the forecast.

| Receiver | Forecast | Independent finite replay |
| --- | ---: | ---: |
| Recombined first-rail port | .42014 to .42467 | .422381 |
| Second-rail reference | .58146 to .58171 | .581590 |
| With one lower, forward | .93024 to .93029 | .930265 |
| With one lower, reversed | .72097 to .72114 | .721060 |

## Counting assumptions

Each precision setting uses two million independent simulated
trials. Each family uses ε = √(log(2k/.01)/(2n)) + 10⁻¹⁰
with n trials per setting and k binary proportions. The
simultaneous risk bound follows by adding the individual
two-sided Hoeffding bounds, including marginals of the same
multinomial. Use k = 13 for the twelve turn prices and neutral
rate, 12 for the three calibrated work settings and their three
readers each, and 20 for the sixteen motion rates and four
held-out occupations. Propagate endpoints or conservative
intervals. Each held-out count must agree within its own
allowance of the corresponding forecast interval. The families
have separate 99% statements.

The count intervals apply to the specified simulation kernels
and do not bound systematic error in the construction. The
finite spectral and address residuals are separate numerical
checks. The second implementation checks an implication of the
same assumed contact using withheld configurations. External
experimental evidence would require independent detector data.

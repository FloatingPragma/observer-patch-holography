# How does an electric record select a spin response?

## Locate the charge axis

Use the [booked matrices](../../charts.py) for all 120 signed
charts and Q = diag(1,1,1,0,−3) in thirds. The [exact chart
check](../../CHARTS.md) gives four elements commuting with Q.
The [axis replay](axis.py) identifies them as I, h, Z and h⁻¹
in that order. Z is the central lift, h² = Z and h gives +i on
the lower. The latter observation names an orientation. The
word numbers in the deposited order are 0, 113, 1 and 112.

Two words t and u give the same oriented electric operator
tQt† = uQu† exactly when u⁻¹t commutes with Q. This partitions
the words into 30 right orbits. Launch a lower through the word,
apply one of the twelve vertex settings and read the lower. All
four words in each orbit give the same probabilities. One
setting has at most nine distinct nominal probabilities. Of 66
pairs of settings, 54 separate the 30 rows. The first two have
minimum separation .09549 in the larger coordinate difference.

At 100,000 simulated trials on each word and setting the
simultaneous 99% Hoeffding allowance over all 1,440 rates is
.007929 rounded up. Comparing the first two readings with the
calibrated panel gives one orbit per launch. The other ten
settings have maximum absolute discrepancy .00512. These are
comparisons of ensembles. They give no identification of a
word on a single shot.

Coherent controls distinguish words with identical charge
probabilities. Compare h against idle with two relative phases.
The two sum ports have probabilities (1+Re z)/2 and (1+Im z)/2
for return amplitude z. On the lower the unmarked readings are
1/2 and 1. At each pulse the change in outward flux is the
change in stock charge. Thus the cumulative change depends
only on the terminal charge. The replay retains the intermediate
field prices. Copying the change after every pulse reduces the
two probabilities to .45628 and .50795. Only the histories with
zero change at each pulse can interfere with idle in that
control. Pulses are booked operations. The calculation does
not add free release intervals inside a pulse.

## Compare two paths on all 120 inputs

Write L and R for left and right multiplication of a word.
For a vertex action choose the [lift Wⱼ](../turn_pairs/LAW.md)
whose fifth power is Z. On a stock with electric record q,
compare idle with

    Tⱼ = (−i)^q L(Wⱼ) R(h).

The [implementation](contact.py) puts a neutral single and a
vacancy in the odd state of a two-holder contact. Each active
comparison gives that state phase −i. Enable q modulo four
comparisons in three matched intervals, parking the others
with the field zero. The finger returns to the same input.
This construction requires a coherent control on the local
signed charge difference from the reference, with no copy of
the count retained. The charge response composes under addition
of signed cuts. The choice of this control is a hypothesis.
Its position inside the route is part of the apparatus. It is
not the undisclosed phase of an ordinary bare swap.

Use the difference-port price, twice g times its probability,
averaged over the twelve vertices. The measured operator is

    M = (g/24) Σ (I−Tⱼ)†(I−Tⱼ)
      = g(I − C J),
    C = Σ L(Wⱼ)/12,     J = Re[(−i)^q R(h)].

Here Re is the Hermitian part. Opposite directions are inverses,
C is Hermitian and the left and right actions commute. The
static sector generator uses the average of these comparisons.
The three-interval implementation verifies the controlled
route. It supplies no equality between its gate duration and
a single interval of evolution under the averaged generator.

## Why the low line selects two columns

For q = −3 the factor (−i)^q equals −i. The real part of −ir
on a right eigenline of eigenvalue r is 1 at +i, −1 at −i and
zero at ±1. The [parity identity](Reading.lean) gives
J² = (I−Z)/2. All sixty even modes have price g. On the odd
space C is minus the native vertex sum divided by twelve.

The [integer adjacency proof](../charged_words/SPIN.md) gives
the two irrational eigenvalues of that sum and multiplicities
on the odd space. The others are −3 and 2. Their multiplicities
follow by dimension and trace zero there. Complex conjugation
interchanges the two right senses. The following entries are
offsets from 1 in M/g on r = +i.

| Offset | Multiplicity |
| --- | ---: |
| −(1+√5)/4 | 2 |
| (√5−1)/4 | 2 |
| −1/4 | 8 |
| 1/6 | 18 |

Reverse every offset on r = −i. The minimum is attained only
on the first pair with r = +i. The next price is .54269678.
Reversing h selects the conjugate sense at the same minimum.
Keeping the right change without the charge finger admits a
zero-price constant. Retaining the finger but dropping the
right change gives g on every column. These controls use the
same left chart moves.

For each charge orbit take the four amplitudes proportional
to the conjugate native return of I,h,Z,h⁻¹ on the lower.
The resulting projection agrees with the measured r = +i
space. In the 120-column table h is conjugate to the half
turn used on the [30-seat comparison](../turn_pairs/law.py).
A right translation implementing this conjugacy commutes with
every left operation. Both rails restricted to that subspace
therefore reproduce the complete address response of that
comparison. The replay verifies the matrix action at all 64
pitches to within 5 × 10⁻¹⁵ in Frobenius norm. Neither the
supply nor the impulse launch uses that projection as an input.

## Other charged and neutral controls

In place of the charge finger, apply the inverse of the native
h word to the material stock. The native action on the five
inputs is diag(−1,−1,1,−i,i). Thus both mechanisms have the
same complete lower operator. The native version gives minimum
.361798 to two colours and zero to the third, despite their
equal electric readings. It gives the upper a minimum of
.149998 in the conjugate right sector. The electric version
leaves the upper constant available at zero and treats the
three colours alike. A colour and a lower coincide modulo four.
Their full electric cuts have opposite signs and unequal sizes.
The [partner experiment](METERS.md) distinguishes the two
versions without reading a colour.

## Are the registered controls preserved?

The [five-input check](baseline.py) gives each mobile or held
stock its own 120-column address starting at identity on the
first rail at zero pitch. The active transfer carries the
address. The charge-dependent comparison commutes with that
transfer because the same address price applies at either end.
The other four stocks carry their ordinary held fields. Every
input contains one copy of each stock. Returning the address
registers coherently in stock order therefore leaves the same
product on every branch. The operation must include the held
reference and avoid copying the assignment.

Apply the original [delivery filter](../../delivery.py) to the
actual transferred columns. With the common ordering all
904,320 joint probabilities agree with the deposited response
times success to within 3 × 10⁻¹⁵. At two counts success is
.997189, refusal .002228 and missed arrival .000583. Leaving
registers in holder order instead gives complete-column overlap
probability .89823 and maximum probability change .03610. Both
versions have joint response rank twelve on detector setting
30. Coherent overlaps matter even at unchanged rank.

This proves a scoped transfer on a dressed comparison. It
assumes the transport and sorting of the address registers.
The costs of provisioning them and the bare detector response
differ from those of the native release. This test is silent on
the other registered preparations, arbitrary primary histories
and the preservation of the full candidate scorecard.

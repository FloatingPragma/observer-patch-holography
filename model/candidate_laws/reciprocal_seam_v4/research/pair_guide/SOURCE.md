# What pays for one more stock on each arm?

**The battery and the switch both matter.** At zero battery drop
the mean work in each emitted contact is positive. The conversion
sign is negative. Disconnecting the coherent source supplies the
work on this booking.

## The physical records in the construction

Use the [signed alphabet and electric source](../electric_source/WORK.md).
A lower has charge −3 in thirds and its conjugate has +3. The
choice to use conjugates matters. Creating just three colours and
a lower from vacancies preserves electric charge but changes the
[central charge](../price/STAR.md). In the signed extension the
conjugate has the opposite central charge and signed load too.

Two copies of the three-contact [guide](../open_guide/GUIDE.md)
start with B full and both A ends empty. Use the [balanced
branches](../balanced_tip/README.md) with R biases (1,−2,0)
and (3,1,−1). Conjugate every right-hand charge, field and
supply. This preserves all square prices and the occupation
matrices. Each half uses its own spine supplies. Replace both
donor links by one common two-link connector. The first entry
in the reusable spine array only indexes the number added.
Its matched cost is constant and no donor operation acts there.

Orient the connector from left to right with initial fields
(1,2). For an insertion of charge q on the left and −q on the
right, both fields increase by q. Their square sum changes by
2q(3+q). A nonzero write of unchanged cost selects q = −3.
The two additional fixed exterior readings at the homes and
the intervening relay are determined by these starting fields.
The stock difference from blank changes by one on each guide.

For the right or left insertion use the normalized sum of both
outer home creations. The far alternative crosses every occupied
intermediate seat with its ordering sign and updates the paid
path. The [operator](source.py) checks reversible payments in
both directions. The choice of an even input, the coherent
motion of its supplies and the converter are supplied. This is
a joint operation with finite support. Its implementation by
disjoint scheduled v4 visits is open.

Each conversion moves a colour through both links of a separate
battery. Its fields u,v fall by one and the drop is n = 2(u+v−1).
Keep one unspent or spent battery and permit the inverse. The
selected amplitude stays κ = g/√10 with g = π/4. In units
z = 1/108 per squared field unit the unspent branch costs nz.
The emitted branch has an optional additional pair price δ.
All common scalar prices cancel within this booking.

## Why moving spectators give a five-state response

On either guide let U be the two-dimensional span of the equal
outer home and equal outer tip. The bridges into B cancel on
U. The [one-stock matrix](../matched_supply/DISPERSION.md) on U is

    M = [[g, −g], [−g, g+9z]].

Its orthogonal complement V is invariant by Hermiticity. The
signed exchanges give the exterior-power action of this
one-stock matrix and the complementary block together. To see
this directly, an allowed hop crosses precisely the intervening
occupied positions. At a contact the zero-, one- and two-stock
diagonals are sums of the single costs after subtracting the
common B scalar. The paid spine contributes no variable price.
Thus the antisymmetric product rule gives each matrix entry.

On one arm the two initial stocks lie in V. Their six-dimensional
space is the exterior square of V. Inserting a stock in U gives
two copies of that space. The creation sign makes insertion an
isometry there. Reverse creation on the selected home leaves
the two original factors. The battery permits no second pair.
Hence on both guides the launch lies in 36 vacuum directions
and 144 occupied directions. The moving spectators have the
same generator in both summands. After removing that common
factor the remaining generator is

    [[nz,   κ e†],
     [κ e,  M ⊗ I + I ⊗ M + δ I]],     e = home ⊗ home.

The [audit](audit.py) constructs all 180 columns by two-stock
minors and actual insertion. The operator residual in Frobenius
norm is below 10⁻¹⁰ at all three settings. The full evolution uses
225 blank and 400 occupied word pairs. The [forecast](plan.py)
uses only the parked estimate of δ and κ, the neutral gain and
the colour scale. The earlier active single-arm fits do not
enter. The three settings were chosen using the small source
response for contrast. The held-out quantities are the occupied
guide outputs. A different relative sign on the two homes
couples to V. Removing the crossing signs also breaks the
reduction. Each changes the predicted output by more than .1
on at least one channel at every setting.

## Energy and uncertainty

On fresh copies let p be emission probability. Let S be the
difference between the two signs comparing blank and the
created home pair, including the battery and both guide
records. Let L and R be mean activation work conditional on
emission. For either arm this equals 2g times the odd rate
plus 9z times the tip rate after recombining the even modes.
Conservation while connected gives

    nz = nz(1−p) + p(L+R+δ) + κS.

Thus δ = nz−κS/p−L−R. A disconnected permanent record of
emission destroys the coherent comparison. Never read the
discharge first on a sign trial. The formula includes the
change −κS on disconnecting the converter. It leaves out
preparing the exterior, the meter operation and its reset.

The [record banks](balance.py) use N = 2²⁹ independent draws
per setting. Use ε = √(log(2·498/.01)/(2N))+10⁻⁸ on each
marginal, twice that on S. This family includes every delay
rate. Use the extremes of the input intervals and require a
resolved positive p. The [parked bank](../electric_source/WORK.md)
and neutral and colour calibrations retain their own .01 risks.
For half-widths u on g and v on z, the reduced generator
uncertainty is at most

    Δκ + max(|n|v, Δδ+4u+18v).

At count eleven allow 22 times this bound plus 10⁻⁸ on each
predicted probability. Five outcomes are blank and the four
ordered uniform seat pairs. Count all other outputs separately.
The largest observed discrepancy on the ordinary settings is
below .000148. Every added-cost setting exceeds .018 against
the same forecast, beyond its .009269 allowance plus counting
error. Risks across families add.

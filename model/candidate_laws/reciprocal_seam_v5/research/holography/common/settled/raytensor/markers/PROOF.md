# Two distinguishable marks carry the three alternatives

D prepares label 5, B prepares label 2 and the other homes prepare
label 1. Each receiver can distinguish these three sharp labels.
On every accepted trial they report an ordered pair of distinct
locations i,j for the negative and the marked positive when asked
to read positions. A separate set of copies tests coherent returns.
Use the [named homes and initial fields](PLAN.md) and the
[v5 release rule](../../../../../../SPEC.md#release-and-detection).

## The action on a complete list

All sites have load one. Moving the negative changes the fields
on its path from D by four. This follows by cutting each tree
edge and summing the conserved charge minus outward flux on one
side. Exchanging the two positive labels leaves the fields fixed.
Hence every outward field is −2 or +2. The electric term is
68/108 on the 17 setup edges and 28/108 on the seven edges of
the isolated receiver. Leaving the spare edges idle changes
only a common phase on the accepted block.

Write S for the exchange of two sites, acting on both locations
at once. With the common phase removed a visit is

    G = (I+S)/2 − i(I−S)/2.

It fixes the even part and multiplies the odd part by −i. Two
visits exchange the sites and three give the adjoint. This holds
when the two marks are neighbours as well. A transposition takes
the function a f(i) + b f(j) to the same expression with the two
entries of f interchanged. By linearity the same rule applies to G.

In the order DBACXZUT take

    v = (1, −1, −1, 1, 1, −1, i, −i).
    s(i,j) = 1/√56,    X(i,j) = v(i)/√56,    Y(i,j) = v(j)/√56.

The sum of v is zero. Summing over distinct sites gives unit
norms, s orthogonal to X,Y and inner product −1/7 between X
and Y. Thus the following columns are orthonormal.

    s,    plus = (X+Y)/√(12/7),    minus = (X−Y)/√(16/7).

The recorded ranks on DB, BA, AC, CX, XZ, CU, UT are
28, 27, 31, 19, 20, 3, 1. The native list gives the successive
matchings (UT,BA), (CU,DB), CX, (XZ,AC). The comparison uses
(DB,AC), (XZ,UT). Each of UT, DB, XZ, AC sees opposite entries
of v the first time it acts. BA sees two −1s. CU sees two 1s
after UT, and CX sees two 1s. Thus both schedules take v to
−iv and fix the constant. On the displayed columns the exact
action is diag(1,−i,−i). Iterating works for every whole list.
The identity on these columns extends by linearity to inputs
entangled with a reference on which the instrument does nothing.

**What the signs cost.** For a zero-sum vector f, summing over
ordered distinct pairs gives

    ∑ |f(i) ± f(j)|² = (14 ∓ 2) ∑ |f(i)|².

The two signs are mutually orthogonal by exchanging i,j. At each
of the four opposite pairs the odd part of v has squared norm
2 out of 8. At every other visit it vanishes. The odd projector
therefore compresses to diag(0,1,1)/4 at each opposite pair and
to zero elsewhere, with prior motion included. Each exchange
generator is π/2 times this projector. The integrated exchange
action relative to s is diag(0,π/2,π/2) for either schedule.
This is a sum over switched generators. It leaves out setup,
readout and controller work.

## How to prepare the columns

The [sender](apparatus.py) starts at one sharp ordered pair.
Route a visit by complete swaps along the path up to its last
edge, apply the chosen power there and undo the route. Test a
helper by asking for its original label. A successful answer 1
means a positive single stays there. The [receipt](measurements.json)
keeps a bin for each stage at which an attempt can fail.

1. **Order the marks.** Leave D,B alone, swap them or give them
   one visit to obtain coefficients (a,b) equal to (1,0), (0,1)
   or (1,i)(1−i)/2 on the two orders. For the sum take DA, DB,
   BC, BA. For the difference take DA, DB, DC, DA. Require
   label 1 at A and C. Expanding each visit as (1−i)(I+iS)/2
   gives −(I+S)/4 and i(I−S)/4 respectively after those answers.
   The success probability of either test on distinct sharp
   inputs is 1/8.
2. **Spread the mark at B.** Keep D at seat 0. For a populated
   seat u and a fresh seat w, visit u,w. Then visit u,17 three
   times and w,17 once, testing helper 17 after each group.
   The two branches acquire factors (1−i)(1+i)/4 and
   (1+i)(1−i)/4. All other amplitudes stay fixed. Four binary
   splits give amplitude 1/16 at each seat 1 through 16. Test
   seat 16 for label 1. For a fixed mark at D the remaining mark
   is uniform on the other fifteen seats.
3. **Spread the first coordinate.** On seats 0 through 15 the
   accepted amplitude is (a f(i)+b f(j))/16 with f the indicator
   of D. For a seat with m set bits in its index the four
   binary splits contribute (1−i)⁴ i^m / 16 = −(i^m)/4.
   The last visits in
   [wave](apparatus.py) combine phases and permute the desired
   leaves into the eight receiver seats. Require label 1 on
   seats 8 through 15. The retained f is 1/4, v/4 or
   (1+i)(1±v)/8. Substitution gives the stated columns and the
   coherent tests in the [reader](reader.py), up to a common
   phase for each preparation.

The [exact replay](test_release.py) checks every retained coefficient
by dyadic complex arithmetic. The sum succeeds with probability
3/2048, the difference with 1/512 and each other filtered setting
with 7/512. The turned pilots append the two exposures to the
corresponding unturned pilot.

## What the reverse questions measure

Run the filters and adjoint visits in reverse order. Ask for the
original sharp pair and helper stocks. For an accepted column
√p u with unit u the return probability on input ρ is
p times the expectation of ρ in u. This follows by taking the
adjoint of the product including every sharp test. It holds on
the full input space with the helpers restored. The sum of the
three calibrated population readings measures the weight on
the columns. For the direct sharp pair D,B it is 11/224.

The nine questions are s, plus, minus, X, (X+iY)/√2, the two
pilots (s+X)/√2 and (s+Y)/√2, and their quarter turns. The first
three determine the diagonal. X and the split resolve the real
and imaginary parts between plus and minus. The two independent
pilots and their turns resolve the four remaining entries. The
inverse uses the measured preparation frequencies and leaves
the trace free. Joint positions over the four endpoint phases
alone have rank seven as real measurements on the three columns.
Adding one terminal CU comparison raises the rank to nine. The
two single-site marginals have ranks five and seven in the same
test. The [rank and mixture checks](test_release.py) use the
full generator for this extra comparison.

# How do unsigned contacts carry an occupied word?

[Readings](README.md) · [Path](path.py) · [Commands](compiler.py) ·
[Charge comparisons](crossing.py) · [Scalar checks](PaidPath.lean)

## 1 · What pays for a move?

Fix K lowers on N seats. Give the cut after i seats an
oriented field f pointing right. If s lowers lie to the
right, use

    l = max(K−i, 0),   h = min(K, N−i)
    aᵢ = floor(3(l+h)/2),   f = 3s − aᵢ
    Cᵢ = ceil(3(h−l)/2)²,   b = Cᵢ − f².

The other end reads −f. Both outer cuts have f = 0.
Give seat i, numbered from zero, a fixed outward branch
aᵢ₊₁−aᵢ. The three readings then sum to −3 times its
occupation. The endpoint words s = l,h exist and their
fields differ by 3(h−l). Any integer offset covering both
requires a peak magnitude at least ceil(3(h−l)/2).
The displayed offset attains it. This minimizes capacity
per cut for independent sharp reserves funding every word
at that inventory. Shared reservoirs are a different problem.

A rightward move raises f by three, changing b by −6f−9.
Only this cut changes. Use [the local rule](../../../../../work/rule.py)
with lower stock 5. All fields and reserves are functions
of the word. Recombining two histories of that word leaves
no record of the intermediate route. A path with N = 4,
K = 2 needs capacities 4,9,4. Cutting the middle to eight
excludes both words with two charges in the same bank.
It also refuses the transfer from 1010 to 1100. Such a
detector could fake exclusion.

With 94224 seats plus two stores and 47113 lowers the
sum of the Cᵢ is 156862144081036 and the peak is 4994248900.
These are field plus reserve units, priced at 1/108 per
unit in the phase convention. The sum grows cubically at
half filling. The path removes a control at considerable
resource cost. Additional banks require their own budget
or a new calculation on the combined path.

## How does the field wait work?

Attach the [terminal circuits](../LOOP.md) to the fixed
branches. For a first reading d and a last reading e use
the four links d, −3−d, −3−e, e. Moving a lower through
vacancies raises each by three. The four changes in squared
price sum to zero. End at e = −1, −2 on rails A, B and
zero on stores. Add the paired return circuit with
readings −p, p−3, p−1, 2−p in the earlier orientation.
Balance remaining charges with frozen paths as there.
Each vertex needs at most three incident links.

Visit all wires with the same loading instruction, including
empty wires. At the stop the path reserves stay fixed.
The field change in squared units is (6p−9)(n_B−n_A).
Here n counts occupied terminals on each rail. The empty
cost of the return is unchanged from the earlier circuit.
The rest of the baseline is independent of p and of the
word at fixed K. Thus the same uniform filled minimum
and mirror convention apply to the specified target
generator. At p = 2 the costs are −3 and +3. Unload by
reversing the wire writes. The [tests](test_paid_path.py)
exercise every word on three small circuits, measuring
the work on each link and checking the opposite copy.

Give every delivery link nine units of initial credit.
All initial readings are between −3 and zero for p from
zero through three. The required increment 6f+9 is
at most nine. Use two paid visits per wire step, including
vacant ones. A larger winding range needs a common credit
at least max(9, |6p−9|) throughout. The 94226 positions
above need 471128 delivery links and 4240152 units of
credit in addition to the path. Write L for this credit
and Δ for the total field increment of a word.

On loading, the delivery reserves hold L−Δ. Set their
price coefficient to zero for the wait. The switch
work is Δ−L. The reverse switch costs L−Δ since no
occupation changes during the wait. Both switches act
uniformly across all wires. Relative to the loaded store,
the net waiting generator differs by Δ. The experiment
uses the measured switch differences for loading one
lower on A, B or the store. They agree with the field
ledger. All reserves return exactly after unloading.

Leaving the compensating price on cancels the entire
signal. The occupied test then gets zero misses on the
reversed release. Keeping a distinguishing work pointer
would also change the interference. Reversible coherent
switching by an external controller is an assumption.
This account covers the switch work on every sharp
word and hence its mean on a superposition. It provides
no price for constructing or powering the controller.

## Why four visits?

Write S for the paid involution on an edge, exchanging
10 and 01 and fixing 00 and 11. The stored field and
reserve contribute a common phase at fixed inventory.
One matched visit with this phase removed is

    V = exp(−iπ(I−S)/4).

The switched term commutes with the total stored price,
and its expectation is unchanged through its own visit.
Switching it on and off therefore has zero net mean work.
Scalar voltages are external and diagonal, also leaving
the stored price unchanged. The uncompensated v4 control
retains every f²/108 during each visit. The tests compare
it with the original [sector generator](../../../../../../dynamics.py).

On 10,01 the visit is aI+bX with a=(1−i)/2 and b=(1+i)/2.
V² = S and V⁴ = I. Put Z(θ) = exp(iθ(n_right−n_left)).
In chronological order apply three visits, Z, one visit.
Then V Z V³ is the identity on 00 and 11, while on a
single charge it gives

    R(θ) = [ cos θ   −sin θ ]
           [ sin θ    cos θ ].

For any fixed depth d of these visits interspersed with
arbitrary additive voltages, divide the determinant on
the two one-charge inputs by the product of the amplitudes
on 00 and 11. Common phases and voltages cancel. Each
visit contributes −i. A family containing true idle on
all inputs must therefore have d divisible by four.
Zero visits cannot mix seats. Four is minimal for this
fixed schedule on an isolated funded pair, with no other
operations or auxiliary modes. True idle is an instrument
condition, testable against a spectator at fixed inventory.

The six-visit alternative applies exp(iπ n_right), V²,
then the four-visit sequence with angle θ−π/2. Its
one-charge matrix is identical at every θ. Its 11
amplitude is −1, including at the zero command. Pad
the shorter arm with two inactive stops for comparison.
Single-charge data alone allow both.

## How does this extend to a whole chart?

For a neighbouring rotation the ordered exterior product
acts on 00 by one, on a single charge by R and on 11 by
det R = 1. No occupied index lies between neighbours.
An additive voltage gives the product of its occupied
phases. Composition proves the exterior action of every
schedule, including on coherent inputs entangled with
a reference. To compile a one-body unitary, eliminate
below the diagonal from bottom to top in each column.
Remove the two row phases and use a real rotation to zero
the lower entry. The final triangular unitary is diagonal.
Apply those phases and reverse each elimination. This
costs at most N(N−1)/2 rotations. A nonadjacent exchange
thus acquires the occupied sign through the same pulses.

This proves synthesis at specified stops. The directional
two-tag transfer and the preparation are inputs. A compiled
release has no claim to a free continuous generator between
stops. On one reflecting booking the direct simulation
of all 70 four-lower inputs at three counts agrees with
the minors within 3 × 10⁻¹⁵ in amplitude. Changing all
rotations to the six-visit version gives a maximum
column total variation above .96 in this synthesis.

## 2a · Which readings distinguish the orders?

Start at 110. Rotate the last pair by π/4, the first by θ,
then undo the last-pair rotation. With c = cos θ the
probabilities in order 110,101,011 are

    ((1+c)²/4, (1−c)²/4, (1−c²)/2).

Indeed the two interfering amplitudes before the last
step are 1/√2 and c/√2. Changing only the middle command
negates the first. Keeping a copy of the first split
removes the cross term. At θ = π/3 the first probability
is .5625, .0625 or .3125 respectively. With uncompensated
v4 visits it is .55904182.

For the two-source comparison, bring the two measured
doublets to four consecutive positions in the decoded
basis. Use the [neutral calibration](../electric_turn/ROTATION.md)
and [filled exchanges](../electric_turn/READOUT.md).
For cyclic adjacent axes with transfers A,B select by
(I ± i A†B)/2. Start each doublet maximally mixed.
Include refusals. Interleave the middle two positions
by R(π/2), rotate the outer two pairs by −π/4 and π/4,
then undo the interleaving. The negative angle compensates
a minus on the routed single input. The first attempted
setting used two positive angles. The one-charge calibration
rejects this setting, retained as the unmatched control.

## 2b · Do both homes see the same exchange?

At each home the four-visit mixer gives at most one
same-output event per 2³⁸ trials for equal filters on
each axis. Opposite filters give .1249989 to .1250008
of all trials. Replacing just the interleaving and its
return by six-visit commands preserves the one-charge
matrix and gives about .125 for equal filters on Y and Z.
The unmatched control also gives about .125 there.
X alone misses both failures. The count calculation keeps
the corrected transfer phase. The four omitted-port
allowances sum to less than 2 × 10⁻⁷ in probability.
These comparisons discriminate the specified commands.
They leave open the realization of exchange under free
motion in a reconstructed spatial volume.

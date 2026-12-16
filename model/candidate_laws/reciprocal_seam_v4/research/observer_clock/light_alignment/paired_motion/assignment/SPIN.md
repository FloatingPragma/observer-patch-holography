# Does the moving terminal determine spatial spin?

**Following the moving end with 99% reliability limits
the sign reversal probability to 3.96%.** Perfect reversal
requires giving up at least half the tracking probability.
A compensated charge exchange attains this boundary when
the angular controls are supplied.

[Observers and charges](README.md) · [Rotations](turns.py) ·
[Tests](test_assignment.py) · [Identities](Assignment.lean)

## Which turns do the observers compare?

The two homes use their [paired positions](../README.md).
At each of the 933 complete neighbourhoods compare the
16 outgoing directions relative to the centre. Write
L = Y−Z and R = Y+Z for the two planar increments.
A positive quarter turn about X takes (L,R) to (−R,L).
A half turn about Y takes them to (R,L) and negates X.
Both permute the directions and exchange the moving
terminal on each single step. The optical and signed
permutations agree to within 2.3 × 10⁻¹⁰ in each
coordinate. This concerns local direction sets. It
asserts no symmetry of the electric prices or of the
graph at two steps.

Suppose that the two sharp charge placements at the
centre transform by tracking which end moves. Any
unitary U for the quarter turn is then off diagonal,
including arbitrary phases. Its square is scalar and
commutes with every half turn V. A one-dimensional
compression also commutes. By contrast a spatial spinor
has anticommuting lifts for the two perpendicular half
turns. Split a control coherently between U²V and VU²,
then recombine. The difference port has probability

    ‖(U²V−VU²)ψ‖²/4

on any unit input ψ. This removes arbitrary scalar
phases of either command. The two predictions are zero
and one. It is a test of the relative order of calibrated
commands. It says nothing about an isolated overall phase.

## How much can imperfect tracking change?

Let m be the probability to stay at the same end under
U, the same for either sharp input by two-dimensional
unitarity. Up to scalar phase write U = aI + iB with
a real, B traceless Hermitian, B² = (1−a²)I. This
follows by taking out the square root of the determinant
and adding U to its adjoint in that convention. Since
a is the real part of a diagonal entry, a² ≤ m. Only
2iaB in U² contributes to its commutator with V.
The triangle inequality bounds the probability by

    4 a² (1−a²) ≤ 4m(1−m)    for m ≤ 1/2.

The last difference is 4(m−a²)(1−m−a²). Taking B
along the exchange matrix and V along a perpendicular
Pauli axis saturates the bound. The [Lean identities](Assignment.lean)
check the scalar step and the two exact gate orders.
The tests also vary the two unitaries independently.
This exclusion assumes a common two-dimensional space at
the fixed centre, with no route memory left by a command.
It permits neither a conclusion for larger spaces nor
a spin assignment from exchanging two particles alone.

## What does a compensated instrument achieve?

The placements of the lower at a,b have different
[prices](../WORK.md). On the lowest shared column v
the root mean square price difference is .02504942.
Evolving for eight counts with ordinary hopping and
the two separate holds gives squared overlap .975074
and position total variation .055923. Swapping the
assignments between two four-count holds and restoring
them with transport off gives equal phases. The
calculation agrees within 10⁻¹⁵ in norm. Simultaneous
motion with this mean generator is a design input.
A finite sequence need not implement it.

With other motion disabled, bring the first mark through
vacancies to the neighbour of the second, apply the
two-site exchange and undo the approach. This implements
a placement exchange on a single occupied booking. Use
the prepared memory coordinates, reversible field adjustment
and compensated holding phases. On the [booked routes](../echo.py)
a full transfer requires at most 128 forward contacts
and 127 returning contacts. Only the charged leg writes
current. The [route reserve](../README.md) covers it.
Apply gates to isolated copies before joining the two
charges. Coherent placement loading into the ordered
pair is supplied.

Write X,Y,Z here for the Pauli matrices on the two
placements. Use U = exp[−iπ(I−X)/4] and V = P U² P†
where P gives phase i to the second placement. Then
U² = X and V = Y. The analyzed axes −X,Y,−Z transform
under these commands by the two spatial permutations
above. The quarter turn misses the sharp transfer half
the time and the order test reverses perfectly. A full
swap as the quarter turn and the same V give perfect
tracking and zero reversal. These two controls use the
same carriers. In a separate [isolated v4 pair](../../../../../dynamics.py)
start 5,4 at zero flux and keep its actual electric
detuning. One service as U gives m = .500302, V misses
a full exchange with probability .002811 and the order
test gives .999982. The phase command P is external
in each comparison.

The [two-charge reader](EXCHANGE.md) checks placement
overlaps on the compensated extension. Write e for the
first sharp placement and D for a phase π/3 on the
second. The table gives contrasts on admitted inputs.

| Inputs | Squared overlap | Three positions | Four positions |
| --- | ---: | ---: | ---: |
| e, e | 1 | 1 | 1/2 |
| e, Ve | 0 | 0 | 0 |
| e, Ue | 1/2 | 1/2 | 1/4 |
| Ue, DUe | 3/4 | 3/4 | 3/8 |

## Can an observer tell the orientations apart?

Adapt the [opposite phase comparison](../../../../../openwave/row_27/ruler_trial.md)
to the placement detector. The three-guide colour
measurements on radius 13952 supply the method alone.
Use only the radius 3000 positions and preparations
here. Each complete neighbourhood contains both triples

    Y, Z, (±√3,1,0)/2.

They have identical pairwise dot products. The signed
route volumes are ±√3/2. All 1866 optical determinants
agree to within 3 × 10⁻¹⁰. Supply the angular encoder
above. The corresponding placement inputs are a = Ue,
b the second sharp placement and c obtained from a
by giving b phase ±π/3. In particular, the phase sense
of this preparation is an input.

Compare the four-position score on (a,b), (b,c) and
(c,a). Both orientations give .25, .25, .375. On fresh
copies apply phase −π/2 or +π/2 to the b component of a
and compare with c. For the two resulting scores S₋, S₊,
expanding half the squared overlap gives

    −2(S₋−S₊) = 4 Im [⟨a,b⟩ ⟨b,c⟩ ⟨c,a⟩].

The right side equals the oriented determinant for
spinor rays in the assigned frame, by multiplying the
three projectors (I+n·σ)/2 and taking the trace.
The [calculation](turns.py) uses the occupied positions
after the two layers, independently of the trace.
It gives .033494 and .466506 for the positive triple
and interchanges the scores for the negative one.
Starting a from the detuned pair amplitudes gives
absolute determinant .86602509. A sharp initial
placement gives zero. The detuned comparison transfers
the amplitudes by a supplied preparation, with no
transfer of the radius 13952 calibration.

These are ideal comparisons of prepared inputs on
admitted circuits. A common unitary on the three rays
cannot change the trace. Conjugating the preparations
with the pulse reference held fixed reverses the sign.
The trial can therefore test the sense of an encoder.
It cannot fix that sense from the positions alone.

The compensation and association of the gates with
spatial bearings are supplied. A controller performing
the same gates on an internal doublet reproduces these
records. Resolving spatial spin requires a relation
between a change in the observers' spatial comparison
and the response of this same charge, independently
of commanding the desired rotation.

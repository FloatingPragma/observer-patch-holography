# How do the occupied charges turn and cross?

[Observers](README.md) · [Direction and exchange commands](angular.py) ·
[Occupied slots](../../../../turn_pairs/OCCUPATION.md)

## Which spatial readings act on the two modes?

Use the two [constant tag columns](MOTION.md) on each
rail. The controller isolates this four-mode subspace
and holds the other occupied modes fixed. Each movement
in the real chart has an orientation d or −d. Reverse
the sign convention on the second copy. Give each
direction weight w times the fraction of bookings
where the move exists. Denote the result by c_d.
Counts of opposite moves agree. The two homes recover
the same matrix

    M = Σ c_d d dᵀ.

Its diagonal is about .16439, .18921, .18918. The
largest off-diagonal magnitude is .00444. For a unit
bearing n set the scalar command on that direction to

    r_d = dᵀ M⁻¹ n / max_j ‖M⁻¹ d_j‖.

The reflected attempts do not take part. Select the
transfer term of Q with the indicated signed exposure
in quadrature. Each scalar is realizable by taking
a half difference of two phase commands since |r_d| ≤ 1.
The controller supplies coherent selection of the
uniform block, both quadratures and compensation for
the common phase. The resulting two transfer matrices are

    R = Σ c_d P_d,      T_n = −i Σ c_d r_d P_d.

R is positive scalar. By opposite pairing T_n equals
−i σ·n divided by twice the maximum in the command.
The tag response here is the one in the release.
Dropping its vector part keeps the same attempts
and makes T_n vanish. A rotating internal tag and
the mapping of commands to directions are design
choices. The measurements test their consequences.

## Turn the *addition* on a filled background

Use the [resonant supply](LOOP.md) for a promotion.
One transfer changes the upper-rail occupation by one
and the supply by the opposite work. In the one- or
three-occupied sector the possible occupations differ
by just one. Tie the two battery levels coherently
to these sectors so their bare energies agree. Apply
the off-diagonal generator of T_n for 19 counts at
exposure .97708, then that of R for five at .82749,
rounded here. For a block of singular value s use
exact exposure π/(2s times the count). Each pulse
completes a transfer, with the second returning the
battery. The mean switch work vanishes on resonance
because each pulse starts in one occupation sector.
Pulse synthesis and block selection are supplied.

For an added charge the occupied modes are A₀,A₁ and
a chosen B tag. Evolve triples by the three-row minors
of the one-mode matrix. For a hole there is one occupied
A mode. In either case the second pulse restores the
initial number on each rail. On the addition, in order
A₀A₁B₀, A₀A₁B₁, the return is U_n = −i σ·n.
Indeed the B column makes the transfers T_n† then R
with two factors −i, and the two filled A columns
contribute determinant one. Repeating twice gives
−I and four times gives I. On perpendicular axes
the two orders have opposite amplitudes. Both facts
are checked against the idle control. Composing two
such half turns yields the spinor rotation law by
(σ·a)(σ·b) = a·b I + i σ·(a×b).

On a mixed addition select (I+iU_n)/2 interferometrically.
The fraction passing this selection and the one at
bearing u is (1+n·u)/4 including failures. The calculation
tests all 256 ordered comparisons on normalized directions.
The nominal tag response concerns these coherent commands
on this apparatus. In particular, resolving individual
electrical seats can read the tag. A measurement even
under spin reversal must sum both slots. Agreement with
a spinor command law alone cannot establish that every
physical bearing is implemented this way.

## What supplies the occupied sign?

Use the [three-port crossing](../../../../flux_turns/EXCHANGE.md)
on the two donors of neighbouring occupied modes. Decode
the requested output word with the coherent record retained.
Two adjacent occupied ranks have adjacent donors. On their
common fork compare a crossed path through the spare seat
against a retraced path. Both close their fields. The
[direct permutation](../../../../flux_turns/junction.py)
on the two parallel odd inputs gives relative sign −1.
Other fork edges stay closed. The powers on the delivery
paths cancel on decoding and re-encoding with the same
word convention. An unused crossing needs the same
reference phase. The odd carrier and route control are
supplied. The plain v4 swap on two identical stocks
would leave them fixed.

Consequently adjacent mode interchange is +1 on 00,
ordinary interchange on 01 and 10, and −1 on 11.
Bringing any two modes together this way, applying
their number-preserving two-mode gate and undoing
the route gives the antisymmetric lift. To see the
full action, order the occupied columns. A transposition
of two occupied columns changes a determinant's sign.
One-mode phases and adjacent two-mode rotations give
the corresponding minors by multilinearity. Elimination
by two-mode rotations and phases generates any finite
unitary. This implements the declared dΓ dynamics with
coherent routing and exact synthesis as assumptions.

Take independent copies of the addition. Filter the
two B tags at equal or opposite bearings. Interchange
the two pairs of B modes with adjacent gates at
indices 1,0,2,1 starting at zero. The two filled
backgrounds contribute even parity. Compare against
idle. Equal selections give probabilities .25,0,.75
for difference, sum and refusal. Opposite selections
give .125,.125,.75. Bypassing the occupied sign gives
0,.25,.75 for equal selections. These readings concern
two copies with a controlled comparison. No exchange
statistic is inferred for an uninstrumented v4 collision.

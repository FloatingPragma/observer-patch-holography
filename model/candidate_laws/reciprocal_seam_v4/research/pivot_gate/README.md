# Can one stock cross a second stock without leaving a new record?

**Yes with coherent control at the middle holder.** On the enrolled route
18–1–3, two pivots deliver every single from 18 to 3. Holder 1 recovers
its original single after each pivot. Both electric readings travel with
the charge. All twelve directions of the original booked comparison
remain visible on the protected five-level interface.

[Equal-price control](GUARD.md) · [Electric phase control](PHASE.md) · [Circuit](circuit.py) · [Detector](detector.py) · [Receipt](result.json)
· [Checks](test_gate.py) · [Original service](../../../reciprocal_seam/SPEC.md#material-repair-and-booked-measurements)

## Precisely what is reused

Write a,b,c for the stocks at L,M,R and f,g for the outward readings
on L→M, M→R. A single has label 1 to 5. The coherent circuit is

1. At M compute “my load is one” into a blank bit by XOR.
2. Exchange M,R using the [original full electric exchange](../../../reciprocal_seam/electric.py).
   This must be a whole exchange, including when both stocks are singles.
3. On L,M use the [coherent tie](../ties/README.md) if the bit is set and
   these two current stocks are a vacancy and a single. Otherwise do nothing.
4. Exchange M,R again and clear the bit by repeating step 1.

The first exchange parks b at R. The conditional tie acts exclusively on
a,c at L,M. The second exchange restores b, so uncomputing the bit works
also on superpositions. Conditioning the tie leaves no extra mark. On its
two active columns let W be the staged charged write and J reverse the
private contrast. The circuit checks JW = WS, where S includes the electric
update. Thus (I+iJ)W/(1+i) = W(I+iS)/(1+i). The pulse stays in the image
of W, so undoing W restores the collar work exactly. The turn uses the
fixed half-exchange phase. It uses no fitted angle.

The gate needs two enrolled gateways, three ordered pair operations and
coherent private work. No extra label, balance register, neighbour or
persistent pointer is used. **The compound service is a proposed rule.**
The parent returns the quiet branch unchanged, and its booked services
supply no automatic sequence of these operations. The coherent contrast
pulse, its control and the reservation of the three participants must be
allowed. A later triple sharing any of them must respect that reservation.
One pivot has range two measured in gateways. In an active preparation R can
distinguish a single at L from a vacancy with one-pivot arrival probabilities
1/2 and 0. Each elementary step still acts on neighbours. No clock rate
follows from the gate count.

There is a simple obstruction to dropping the coherent control altogether.
Restrict each seat to a vacancy or a neutral upper on zero electric links.
Every unconditional full swap, vacancy tie and their inverses commute with
the operator J₊ that sums a vacancy-to-upper replacement over the seats.
The pivot fixes 100 but changes the 110 term of J₊100 = 110 + 101.
Consequently no word of those unconditional gates implements this pivot.
This argument uses binary occupancy as an algebraic test and says nothing
about physical spin. It does not exclude different coherent controls.

## What either end can read

For b a single and exactly one of a,c a single with the other vacant,
the two outgoing alternatives are

    (a,b,c, f,   g)     with amplitude (1−i)/2
    (c,b,a, f+d, g+d)   with amplitude (1+i)/2,    d = q(c)−q(a).

All other inputs return unchanged. The active two-column matrix is
unitary and squares to the complete outer transfer. In the switched
branch M→R first changes by q(c)−q(b), then by q(b)−q(a). The sum equals
the L→M change. Each elementary exchange preserves charge minus outward
divergence at every holder. [The check](circuit.py) compares the compiled
and direct maps on all 343 stock triples and both initial readings from
−3 through 3, giving 2,450 active and 14,357 fixed columns. The algebra
places no cutoff on the fields.

**Electric cost remains open.** The electric price change of the switched
branch is d(f+g+d)/9. On zero links the lower costs one unit. Even a neutral
delivery may stage a charged middle stock temporarily. The circuit conserves
Gauss balance and makes no claim of conserving squared electric work.
It assumes no face or price update inside or between the matched pivots.
As a separate control, insert one diagonal phase exp[−i(f²+g²)/108]
between pivots on initially zero links. Delivery becomes cos²(qᵢ²/108),
or about .99307 for the lower. Copying the first pivot's endpoint loads
to an unread pointer reduces two-pivot arrival to 1/2 for every single.

## The whole booked detector

Use fresh preparations on the mounted Level 1 graph of release
`20261203-electric-seams-v1`, seed `2026120113`, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The archive authenticates the connections. The route and comparisons
are supplied. There is no direct 18–3 contact.

For input i at 18 put the four complementary labels in ascending order
along 18–28–66–25–1 with the [held electric partial sums](../../CELL.md#source-and-reference).
Holder 1 is already the final reference stock. The reference is held
coherently, including its temporary routing during each gate. No sixth
stock is needed. The two active links start at zero and the joint source
is balanced. On fresh copies, 3 checks arrival and the endpoints compare
opposite electric readings. On the detector copies there is no such
intermediate read or filter.

After two pivots both active readings are −qᵢ. Use either supplied
[calibrated receiver arm](../../GAUGE.md) at 3, with the same phase
reference. For output k the driver takes qᵢ−qₖ. Two further pivots
return k to 18, restore the middle and leave qₖ−qᵢ on each traversed
link. Tracing both final links and the net draw gives the original three
residual sectors, of sizes 11, 1, 1. The check sums all outcomes with
the joint reference and compares 120 charts × 157 trials × 24 blades ×
two arms with the hash-checked table. All **904,320** probabilities
agree to within 5 × 10⁻¹².

| Chart 30 | Raw | Corrected | Joint | Largest probability shift |
|---|---:|---:|---:|---:|
| Coherent | 9 | 10 | 12 | < 5 × 10⁻¹² |
| Copy arrival flux and leave it unread | 4 | 8 | 8 | .199219 |

At rank tolerance 10⁻¹⁰ the smallest coherent joint singular value is
.00410136. These are calculated probabilities. The check preserves
supplied directions on the same protected code. It does not force the
port menu, classify a larger service or establish the global gauge quotient.

Run from the repository root

    m=model.candidate_laws.reciprocal_seam_v4.research.pivot_gate
    .venv/bin/python -B -W error -m "$m.detector" --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_gate"

Omit `--mounted` to use the deposited archive.

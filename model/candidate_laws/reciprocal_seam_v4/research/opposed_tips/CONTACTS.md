# How do the opposed electric readings pay for motion?

## Price the terminal words

The [routing array](../turn_pairs/OCCUPATION.md) carries
lowers from a fixed stock to any requested binary word of
the same inventory. Its two-link wires have initial readings
−1 and −2 in thirds. A transfer changes these to 2 and 1.
The total of the two squares stays fixed. All idle wires
contribute to the initial bill. Each terminal mode has its
own seat. Internal labels include position on the row, sign
of the terminal pair, home or tip and one of sixty chart
slots. Coherent decoding uses the same canonical route on
each return. Reading and copying a path before recombination
would change the experiment.

For every pair of signs the tip seats have one additional
link at the end of their routes. Its initial outward reading
is f for the first sign and −3−f for the second. A lower
raises that reading by three and lowers the opposite copy by
three. Subtract the initial squares, including the bill of
the unused link. In the order first home, first tip, second
home, second tip the four differences divided by 108 are

    (0, d, 0, −d),     d = ((f+3)²−f²)/108.

Thus the second tip releases field work. No negative electric
square is needed. The two nearest priced choices tested here
give d = 1/12 and 1/36. An upper leaves all readings unchanged.
Every extra lower changes the sum at the receiving terminals
by −3 in charge thirds. The balancing change is at its donor.
Removing a lower reverses the signs.

The [explicit routing test](terminals.py) uses these four
seats and a fifth parked seat. It checks all 32 words for
each field setting and each weak label. The array uses 164
links, no more than three at a holder. With 11111 occupied,
112 transfers deliver the five stocks. Reversal restores each
link. The extension to more modes uses the same routing
construction with independent terminal links. A complete
physical implementation of the coherent controller is an
assumption. The replay simulates the encoded terminal
dynamics and tests the routing separately on five seats.

## Use positive sign comparisons

Let Z be +1 on the first sign and −1 on the second.
For each Hermitian involution F read its negative flag.
The work operator is g(I−F). Its expectation is twice the
measured bare gain g times the negative probability. The
parked seat receives five pairs of opposite comparisons
costing 10g altogether.

Use the [charged contact](../charged_tip/CONTACT.md)
with exchange S and home test T = diag(B₀,I). For each
U in {S,T} choose the two probes −Z and ZU. Their total
relative to the corresponding parked pair is gZ(I−U).
This fixes the sign convention and the strength. The
electric differences give Z times d on the tip. Write

    M = g(I−S)+g(I−T)+d Π_tip.

For either positive d the lowest charged pair and the zero
price of the upper follow from the same two-column calculation
as on the isolated link. In particular with c = cos(π/5)

    m = g + d/2 − √(g² + gdc + d²/4).

The input includes no value for m. The two sign comparisons
per U have a limited minimality property. When both signs
of U occur, Z(I−U) has three distinct eigenvalues, 0 and
±2. A constant plus any single scaled involution can have
only two. This counts probes for one such term alone.

## Add a step in each direction

On the weak inputs let σⱼ be i times the signed left half
turn on each of home and tip. The [spatial action](../chart_links/CHARTS.md)
commutes with the right operations and with the tip test.
It has σⱼ² = I and σ₁σ₂ = iσ₃ with its cyclic partners.
Opposite orders anticommute. On each axis route the positive
half-turn flag one holder forward and the negative flag one
holder back. Keep the two paths coherent. At pitch pⱼ its
unitary Uⱼ is cos(pⱼ)I − i sin(pⱼ)σⱼ.

Let A(U) exchange the signs with upper-right block U and
lower-left block U†. On each axis compare −A(I) and A(Uⱼ).
Subtracting the parked pair leaves g A(I−Uⱼ). The full
[sign sum](contacts.py) above the store is

    H(p) = [ M   D  ]    D = g Σⱼ (I−Uⱼ).
           [ D† −M  ]

The sign pattern and shared gain implement an architectural
choice. The two rest blocks use the opposite electric bills
and the four measured comparisons. Reversing only the second
field so it equals the first keeps the addition reading.
At f = 0 the same prepared withdrawal then gives −.006890
and only 90 of 240 columns lie below the store. Half filling
the second seats would no longer minimize work at that count.

Commutation cancels the off-diagonal terms of H². The three
anticommuting axes give DD† = D†D = g² L(p) I with

    L(p) = Σⱼ sin²(pⱼ) + (Σⱼ (1−cos(pⱼ)))².

For each price λ of M the two energies are therefore
±√(λ²+g²L). For positive d the negative half is filled at
minimum work for that inventory. A further lower at minimum
cost has energy m and lies on the spatial pair at p = 0,
since L vanishes only at the origin modulo full turns.
The zero price of an upper allows degeneracy there.

## Which mass does the velocity probe?

On an axis L(p) = 4 sin²(p/2). At zero pitch the upper's
lowest positive line has right slope g. The charged line
has second derivative g²/m. Inverse curvature gives m/g²,
equal to .01230699 and .00423233 in receiver units for the
two biases. In the three-axis continuation the quadratic
term is isotropic. Higher terms depend on direction.
The finite pulse tests use the exact trigonometric law.
They avoid inferring infinitesimal curvature from just
three momenta on a ring.

This result uses the correspondence between a phase
increment and a receiver step. A continuum metric and an
inertial frame shared beyond the guide require independent
records. The rest and motion relation is a consequence of
the chosen anticommuting transfers. The tests ask whether
the same prices, charge cuts, detector probabilities and
controller work actually agree under that choice.

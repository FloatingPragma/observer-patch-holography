# What stays the same as the field travels?

Two signs survive every exchange of the [opposed triplets](law.py).
Each can spread over many homes. A conserved sign can tell
observers which wave they saw without giving them a body at rest.
This calculation concerns the candidate on the Spindle and Loom
bookings. The final law remains open.

## 1 · Substrate

### One triplet for each sign

In the [field equation](THEORY.md), put A = CR and W = (A,L).
Here C reflects each local triplet in its mean. Write S for the
current reciprocal exchange including the link phases and X for
the swap of the two entries of W at each directed port. S and C
act on ports, X on the two entries. Since C² = S² = I, the step is

    W' = C(n S − i b X) W.

Consequently for s equal to +1 or −1,

    w_s = (A+sL)/√2,       w_s' = C(n S − i s b I) w_s.

Each step on each sign is unitary. Each home comparison preserves
the squared norm there. Each link conserves both ends' sum for
that sign. Adding the two signed channel powers recovers the total
and hence the charge transfer. Both signs contribute charge with
the **same** convention. The fields change the same live links.
No assumption of a fixed or external field enters this identity.

A pure sign requires only one triplet. Its other entry obeys L = s A
at every contact. With endpoints i,j the two entrance rows on their
link are (Aᵢ,Lᵢ) and (Lⱼ,Aⱼ), so the second column is s times the
first. The determinant vanishes. The [clock bounds](BOUNDS.md)
then coincide at every exchange, even when the wave spreads.
A launch into the right triplet alone populates both signs equally.

### Can a reader choose another label?

Allow a rank one orthogonal projector on each directed port of W,
different at every home, port and reading. Require it to sort every
input on the specified links with no change of label. In symbols
P' U = U P for the step above. This tests transport of subspaces,
not a projector chosen just to match one particular wave.

On the Spindle arm both b and n are nonzero. Every entry of C is
nonzero. For any receiving home the comparison with each incoming
port k equates **every** outgoing projector to X Pₖ X from the
reflection term. Thus all three inputs there have a common Pᵢ and
all outputs have X Pᵢ X. The neighbouring transmission requires
Pⱼ = X Pᵢ X on every edge. The two comparisons are separate blocks
because neighbours are distinct and there are no self contacts.
An odd closed walk forces Pᵢ = X Pᵢ X. Connectivity then makes P
constant throughout the survey and through time. Its only choices
are (I ± X)/2. The reader checks both graph properties on the
ranged contacts. Loom has b = 0 and admits every constant choice.

## 2a · Observer measurements and effective quantum fields

### How to test the sign without reading L

The [reader](stationarity.py) starts with A from one reported
display at all homes. Give both hypotheses the same observed
phase z at the entrance of each subsequent transfer. For each
hypothesis calculate

    xᵢ = n zᵢ Aⱼ − i s b Aᵢ,        A' = C x.

Withhold **all** later wave samples and exit powers from this
calculation. A pure sign predicts total exit power 2|xᵢ|² on
that port before C. The prediction is conditional on the incoming
transports, which can carry information about past currents.
It does not predict those transports.

For scalar error e = 0.5001 × 10⁻⁶ put d = √2 e. Start with
amplitude error D = d √(3H) in Euclidean norm for H homes. At
each crossing increase D by n d times the norm of the predicted
entrance plus 10⁻¹⁰ for arithmetic. The exact step carries the
previous error with unchanged norm. Only the transport on the
predicted input needs the extra allowance. For each digitized
exit sum use 2D(2|xᵢ|+D) + 2e. The [separate check](sectors.py)
uses both A and L at successive displays. Each measured w has
error at most √2 d per component. It applies the same product
bound locally and the absolute entries of C to the input errors.

### Which stationary distributions are possible?

Fix the sequence of measured links in the law's temporal phase
standard. Consider a second moment K of W that stays unchanged
under each step U. The equation U K U† = K gives commutation
with U and U†. Thus K commutes with

    (U₂−U₁)†(U₃−U₁)/n² = (S₂−S₁)(S₃−S₁).

Two swaps undo each other. This matrix is diagonal on directed
ports with entries (z₂−z₁) conjugate(z₃−z₁), repeated on both
channels. Suppose every pair of ports differs in at least one
triple of reports. Then each port has its own two by two block
of K, with all off-port blocks zero. The same transmission
argument as above makes the block constant across a connected
survey. On Spindle it commutes with X. Conversely any such
positive block works. On Loom any constant positive block works.
Thus every stationary second moment gives **uniform port power**.
This also classifies fixed orthogonal projectors on the whole
space, without assuming locality, by setting K to the projector.

Each product has error at most 8d + 4d². A difference must exceed
twice this and a numerical allowance in some real or imaginary
component. A separate joint box search checks every remaining tie.

## 2b · Emergent consensus universe

### Could a fixed profile turn by different phases at each home?

A changing phase reference between homes can change the second
moment. Here is a different test on the Spindle arm. Allow even
a separate phase per sign at each home. For one sign write its
triplet at home i as gᵢ(t) vᵢ, with fixed complex vᵢ and unit
gᵢ. Write pᵢ(t) = gᵢ(t+1)/gᵢ(t). At one port facing j abbreviate
its entry of vᵢ by aᵢ and the corresponding entry of C vᵢ by cᵢ.
Each edge must satisfy

    n zᵢ(t) gⱼ(t) aⱼ / gᵢ(t) = pᵢ(t) cᵢ + i s b aᵢ.

At any occupied home some port has aᵢ cᵢ nonzero. Otherwise
restrict C to the support of vᵢ. Every principal submatrix of
size k has eigenvalue 2k/3−1 on the mean and −1 on its
orthogonal complement, so none can kill this restricted vector.
Taking the modulus at that port allows at most **two** pᵢ.
Indeed it fixes a real projection of a unit complex number.

Take an edge with aⱼ nonzero, choosing the orientation if needed.
Set Fᵢ(p) = p cᵢ + i s b aᵢ. The ratio of consecutive link
phases must equal

    Fᵢ(pᵢ(t+1)) / Fᵢ(pᵢ(t)) × pᵢ(t) / pⱼ(t).

If aᵢ vanishes, the reverse equation fixes pⱼ. If both entries
are nonzero, reciprocity gives Fᵢ(pᵢ) Fⱼ(pⱼ) = n² aᵢ aⱼ.
When cⱼ is nonzero this determines pⱼ from pᵢ. Otherwise
Fⱼ is constant, forcing pᵢ to be fixed since cᵢ and cⱼ cannot
both vanish. In that last case the product would require
−b² = n². In every case the ratio has at most **four** values.

Five separated increments therefore rule out an active edge.
Six transfers suffice for one such test. Different edges may
supply their exclusions at different times for a claim about
the entire record. The two digitized ratio products each have
error at most 2d+d². Check the same separation by cross
multiplication as well. Constant angular advances stay eligible.

Both exclusions concern a specified history of links. A new
preparation changing those links needs its own test. Changing
relative amplitudes within a home, a moving packet, a periodic
shape or a stationary distribution on different histories
remains possible. Nothing here turns the echo comparison
into an independent physical clock.

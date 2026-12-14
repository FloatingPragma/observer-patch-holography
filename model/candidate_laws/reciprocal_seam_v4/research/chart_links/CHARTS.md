# Which contacts select a spatial pair?

## Build the graph from the port comparisons

The [native charts](../../CHARTS.md) have 60 port maps,
each with two lifts differing by Z = diag(1,1,1,−1,−1).
Keep one slot per map. A change of representative contributes
the measured action of Z on the transported stock. In the
[implementation](graph.py) the slots occur in pairs from the
[oriented electric records](../electric_frame/CONTACT.md).
The two representatives within a pair differ by h, the
charge-preserving lift with h² = Z and return +i on a lower.

Let P multiply a slot on the right by a vertex lift W for
which W⁵ = Z. Let R multiply on the right by h. Apply the
representative signs in both cases. Left multiplication L
is an observer change of chart and commutes with both right
operations. On a lower P⁵ = R² = −I. On a colour both
returns have positive sign. Use the bridge comparison

    B = (R + R†)/2 + (R − R†)/(2i).

It is R on colours and −iR on the weak pair. In particular
B is a Hermitian interchange, B² = I. For a bare multiple of
R on the weak pair, Hermiticity and unitarity leave only the
choices ±iR. The conjugate choice gives the same cost.
Replacing a slot representative by its other lift conjugates
the operators by the corresponding diagonal sign.

The [electric stabilizer](../electric_frame/axis.py) fixes h
up to reversal. Choose W from the twelve [five-step turns](../turn_pairs/LAW.md)
so that Wh has order three on the port names. The twelve
choices separate into four of each kind.

| Order of Wh | Components | Planar | Lowest multiplicity for a lower |
| ---: | ---: | --- | ---: |
| 2 | 6 | Yes | 12 |
| 3 | 1 | Yes | 2 |
| 5 | 1 | No | 2 |

This is a construction choice of a connected planar graph.
The degree bound has a wider domain. On a simple undirected
graph with the 60 port maps as vertices and every left
translation a symmetry, the neighbours of identity determine
the graph by right multiplication. Their set is closed under
inversion. A single generator and its inverse reach at most
five vertices. Two distinct involutions generate words
alternating between them. Each word reduces to a power of
their product or that power followed by the first involution.
Among the 105 pairs the respective component sizes 4, 6 and
10 occur 15, 30 and 60 times. These exhaust degree at most
two apart from isolated vertices and single links. Thus
degree three is minimal in this class. This does not count
the resources of a motion guide or establish uniqueness.

## Measure a price per link

For a link taking j to k with amplitude a, use the term
g times the outer product of |j⟩−a|k⟩ with itself. A
difference flag on that link has price twice g times its
probability, including zero contribution on all other slots.
Internal slots carry the same material at the same holder.
No extra outward charge is moved by changing that slot.
There are 60 circuit edges and 30 bridges. The static rule
sums the 90 terms without dividing by the degree.

    M = g(2I−P−P†) + g(I−B).

The hypothesis is a simultaneous sum of these local prices.
Each has the [v4 exchange](../../SPEC.md) on its addressed
pair up to a change of phase. A positive bridge strength
different from g would have the same minimum if both bounds
are attained. Scaling the circuit strength scales the
minimum. Replacing W by ZW leaves the port names intact
and changes the minimum from .2999954 to .2344931.

For a lower each eigenvalue of P has fifth power −1. Its
real part is at most c = cos(π/5). Since B ≤ I this gives

    M ≥ 2g(1−c)I.

Equality requires both the two longest waves exp(±iπ/5)
on the circuits and a positive bridge sign. The same
conditions make the bridge alone a reference of price zero.
On every colour the constant column has zero total price.
The terms are positive on all inputs.

## Exact multiplicity and preparation

Write T for the sum of the two longest-wave projections
and Q = (I+B)/2. A circuit flag retains both senses coherently.
The five powers of P give

    T = (2/5) Σⱼ₌₀⁴ cos(jπ/5) Pʲ.

Let W₀ consist of the even columns of I+B. Its normalized
columns W₀/√2 span Q. In that basis QTQ has matrix D/20
where D = W₀†(10T)W₀. The [integer check](exact.py)
represents multiplication on 1, i, √5, i√5 by integer
matrices. It verifies T² = T, W₀†W₀ = 2I and

    U = D²−20D,     F = D(U+60I)(U+80I),
    (D−20I)F = 0,   tr F = 192000.

D is Hermitian. The polynomial F is zero on every other
eigenvalue and 96000 at 20. The common space therefore
has dimension two. Every other eigenvalue of QTQ is at
most (10+2√10)/20. The calculation covers the four planar
connected choices and both senses of the bridge.

A starts at the identity slot. Measure Q and then alternate
T and Q for 128 pairs, continuing only on the indicated
outcomes. The [preparation](source.py) keeps every possible
first refusal. Left symmetry gives every sharp slot ground
weight 2/60. Unwanted amplitude before normalization is
at most ((10+2√10)/20)¹²⁸. Division by √(1/30) gives
trace-distance error below 4 × 10⁻¹¹. The yield is
.03333333. These are flag measurements with the contacts
parked. The postselected release starts after acceptance.

## Spatial and exchange readings

On the exact common space the integer check gives
2(Lⱼ+Lⱼ†) = (1+√5)I for all twelve selected vertex lifts.
The central lift acts as −I. The left actions preserve
the pair and two perpendicular half turns anticommute,
so the pair is irreducible. The determinant character is
trivial. Indeed Z is the commutator of two half turns and
the determinant descends to the proper port group. Each
fivefold generator is conjugate to its inverse there, so
its determinant has square and fifth power one. These
turns generate the group. The trace on the selected lift
is therefore 2c. Its other two nonidentity spatial orders
are two and three. Their lifts have squared trace zero and
one respectively by their orders and the central sign.
The fivefold powers follow by squaring the eigenvalues.
Thus the squared traces equal one plus the spatial trace
for every word. The induced action on traceless Hermitian
two-by-two matrices has the spatial character.

The [numerical check](controls.py) uses the prepared input
and its first half turn. The maximum amplitude outside
the pair over all 120 words is below 3 × 10⁻¹¹. The selected
spatial trace is 1.618034 while the native material weak
trace is −.618034. These are different comparisons. The
three half-turn means on the input are −.5, −.809017 and
−.309017.

For exchange use the [two matched fork paths](../flux_turns/EXCHANGE.md).
Represent each slot by the odd combination of its two
lifts, using the lower's native Z sign. Two independently
prepared aligned inputs give difference probability one
to the displayed accuracy. Conjugating one input gives
one half. Idling the local correction gives zero on the
aligned inputs. The [material donor test](../electric_frame/exchange.py)
checks the same sign after decoding the chart. The
[occupied mode construction](../turn_pairs/OCCUPATION.md)
requires coherent routing and the controlled crossings.

## Which v4 comparisons survive?

In a schedule control split each five-cycle into disjoint
layers by assigning its edges 0,1,0,1,2 in order from its
smallest numbered slot. Give the bridge its own layer. Run
each for one count. The sum of the four generators is M.
The [forward and reversed tests](controls.py) give return
probabilities .836787 and .745810. Under the static sum the
prepared pair returns with probability one up to preparation
error. The layered comparison uses four counts for the same
integrated generator. The individual terms do not commute.

For the [native delivery](../electric_frame/baseline.py)
carry one address with each single, including all four held
stocks. Each address starts at identity. With the same
internal generator at both ends the address evolution
commutes with transport. Ordering the outputs coherently by
stock gives identical address products, since every input
contains every stock exactly once. Leaving them in holder
order gives a maximum probability change .117679 despite
unchanged response ranks.

A second control uses the opposite flag on every internal
edge for the second count of the delivery. Each address
is incident to three edges. Therefore M plus its complement
is 6gI. The two commute and their product of propagators
returns each address with the same phase. The switch changes
the mean by 6g−2⟨M⟩, zero on a sharp start. The electric
field and transfer run through both counts. In holder order
all 904,320 joint probabilities agree within 10⁻¹⁴ with the
native panel times success .997189. Refusal .002228 and
missed arrival .000583 complete the result. This proof
requires the reversal of every comparison sign. It covers
the declared delivery with a common clock, excluding general
free releases and the time of apparatus provisioning.

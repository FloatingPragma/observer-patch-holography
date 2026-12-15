# Can exclusion weigh the same response?

**2a · Both banks infer .29419 to .29491 radians per T from
one work difference and exclusion on two moving lines.**
The calculation uses the difference of the first and third
x debits and two joint probability ratios at one address.
The figures require absolute probability errors below 10⁻²⁴.
The two-transfer probabilities are of order 10⁻²⁰.

[Design](PAIR_PLAN.md) · [Calculation](pairs.py) ·
[Antisymmetric amplitudes and plane comparison](test_pairs.py) ·
[Scalar identities](Point.lean) · [Single transfers](README.md)

## Two offers with their own stores

Choose a window extending two meter steps each side of an observed
line centre. Verify the complete compact pointer support for every
mode in or near that window. L adds two lowers. R removes two on
fresh copies. Use the same signed stock both times. Make the second
offer after T local counts only when the first transfers within
the window. Use a fresh supply and random seat choice. The delay
adds the same phase to each accepted component. The spectator
occupations evolve freely. The reference comparison uses two
independent copies and the same gates.

Let P project onto the accepted empty modes for addition, or
occupied modes for removal. A successful transfer with input f
creates the single excitation Pf with its norm retained. A second
success with input g creates their exterior product. The common
energy gate preserves coherence within the degenerate line.
For removal take the conjugate representation. The determinant
of the two-vector Gram matrix gives the same real probability.

For either stock let A and B be the averages of Pf(Pf)† and
Pg(Pg)† over the two independent seat choices. Then

    q = Tr(A) Tr(B),     p = q − Tr(AB),     R = p/q.

Here q is the unconditional joint probability on separate copies,
p on a shared copy. For first success probability a = Tr(A)
the remaining probabilities are a−p and 1−a on the shared copy.
The first store has the [single-offer balance](CLOCK.md#counter-and-work-budget).
The second operates with probability a and has reserve 1024,
so its absolute mean contribution per initial offer is at most
1024a. Each success pays the signed line debit on that store.

## A second mass comparison

For one opposite pair of momenta ±k at energy E there are four
equal diagonal weights in the normalized input. In the two
parity blocks the signed projectors at opposite momenta have
trace of product 2mₖ²/E². Indeed the scalar part is unchanged
and the three kinetic terms reverse. The two diagonal blocks
of the density overlap contribute 4/16. The two cross terms
give 4(mₖ/E)² cos(2k·d)/16 at displacement d. Thus

    R(d) = [3 − (mₖ/E)² cos(2k·d)] / 4.

With zero displacement, √(3−4R) gives the same positive ratio
as the [parity measurement](README.md#remove-the-fee).
Use the first and third x harmonics. Widen each ratio from
the two unconditional probability intervals. Apply the two
internal link allowances before dividing the work difference
by the difference of the inverse ratios. The fit receives
neither a geometry record nor a parity reading.

| First x harmonic | Shared joint probability | Ratio to independent copies |
| --- | ---: | ---: |
| Same location | 3.62408 × 10⁻²⁰ | .62736 to .62743 |
| 512 surface steps along x | 5.04051 × 10⁻²⁰ | .87257 to .87264 |
| Other sheet at same surface label | 3.62906 × 10⁻²⁰ | .62822 to .62829 |

The first two ratios sum to 3/2 before errors. Erasing coherence
between opposite momenta leaves each single price unchanged
and gives 3/4 at every displacement. The exchange inversion then
has no positive resolved ratio. Independent copies would give
one at every displacement. Both banks also predict the reserved
rest debit. Using the measured shift, separation and period,
the cross-sheet tests pass on the two x lines, unit y, the
higher surface-constant line and the lowest mixed x line.
The reduction of the internal coupling to three quarters
gives .22049 to .22133. The slow and shifted controls retain
the ordinary rest value within their own bounds.

## Which spin and which exchange?

At rest a uniform random seat selects the common two-dimensional
projector divided by two after conditioning on acceptance.
Consequently R = 1/2 for every pair of addresses. With the
first supply polarized along positive z, relative preparations
+z, −z, +x and +y on the second supply give 0, 1, 1/2 and 1/2.
For an independent check sum the squared two-row minors for all
incoming seat pairs. The full accepted density at rest also
reproduces all seven conditional [plane-order scores](../turns/README.md)
with the same subsequent coherent controls and sheet detector.
The reversed order has a negative score. This transfer concerns
the accepted doublet and the specified subsequent apparatus.
The local preparation has a different admission rate.

The law supplies the antisymmetric occupation algebra. These
calculations test its consequences on the same work windows.
The charge, exchange and pulse readings do not establish the
physical identity of the electron. At the first moving line even
one expected shared success takes about 2.8 × 10¹⁹ offers.
The joint rates are calculated, with a stated precision needed
for the inversion. No trials at that exposure are claimed.

Run `python -m "$mod.pairs"` with the [module path](CLOCK.md#reproduce).

# Which changes could conserve the energy of a charged contact?

**Changing only the electric exchange matrix cannot give exact conservation of the inherited field quadratic plus any bounded correction, for every input on a live contact.** This holds even if the matrix can read every electric seam on the chart. The result is about a class of extensions. The registered tree and the protected equal-charge exchanges have no such obstruction.

[Measured pulse comparison](neighbour.md) · [Split action](ACTION.md) · [Single-generator control](RANGE.md) · [Independent bridge example](../rest_reference/field_blind.md)

## A bound from two opposite pulses

Take the half-tilt experiment on 84–87. Scaling both displacement components by t preserves all incident electric inputs at the two holders. For an electric interaction depending only on those inputs, every t gives the same transfer probability. In the experiment the signed half-difference of the two field work readings is

    W(t) = −t Δ⟨P⟩/648.

If the remaining price always lies in an interval of width L, each change of that price is between −L and L. Conservation would imply |W(t)| ≤ L. This last step is checked in [Lean](Neighbour.lean). For example, the original exchange price has width π/2. A lower bound .49 on the sharp transfer and t = 2200 would already contradict conservation with *any* price of that width. This is a scaling consequence on the unrestricted oscillator representation. The [unit pulse](neighbour.json) suffices for a price depending only on the two words. The full-tilt unit pulse separately rules out prices confined to those holders' electric and matter readings.

## Even a matrix reading the whole electric chart

Here is a structural argument without the disjoint-pulse restriction on the gate. Fix one orientation a, a nonzero charge write J and two words related by the full exchange. Use the [same regular representation](ACTION.md#choices-and-consequences), with the raw flux held on translating a word and the central flux fixed at zero. In the notation of the [pulse experiment](neighbour.md) write

    E = y + J eₐ P,     K = BBᵀ,     R = I − K/4,
    [yᵢ,pⱼ] = i Bᵢⱼ/(2χ).

The independent electric variable y ranges over one affine circulation plane parallel to the image of B. P is the second word's projector. Work on the noncentral flux directions, so B is injective there. Assume the free step is stable with K strictly below 4 and a live link Bᵀeₐ ≠ 0. A general split visit is

    U = M A(y),     M = exp(−iχ pᵀp).

The two by two unitary A is any continuously differentiable multiplier mapping compactly supported smooth inputs into the finite-energy form domain. This includes arbitrary phases, reorderings confined to the electric part and functions of all the electric comparisons. The multiplier condition keeps the specified charge translation. The magnetic shear M is the parent's exact final operation.

Allow a positive weight W on the electric modes commuting with K and its corresponding weight Wp on the flux modes, with WB = B Wp. This includes W = I and the [principal free generator](RANGE.md#keep-the-exact-free-operation). Write ‖x‖²_W = x†W x. Suppose a conserved price on all preparations has the form

    H = χ (‖p − BᵀE/2‖²_Wp + EᵀWR E) + V.

V may depend on any matter or field readings, with finite spectral width. It can be nonlocal. This class includes arbitrary bounded matter energies. The form compares the same price at both ends of a single fixed contact, without a hidden energy supply. The conclusion below requires the family of preparations, including arbitrarily displaced smooth tests.

### 1. Vary the initial flux

Passing the quadratic back through M changes the minus to a plus in the square, since M† E M = E + Bp. Put L = exp(−iχ EᵀE/2). Then L† p L = p − BᵀE/2. Test U on L†f. The two field parts of the comparison reduce exactly to the forms of

    T = χ(‖p‖²_Wp + EᵀWR E)

on f and on Ff, where F(y) = L† A(y) L†. The difference must stay bounded by the width of V on every normalized test.

Multiply f by a common plane phase translating p by t v for any noncentral flux vector v. It commutes with F and all electric prices. The t² terms cancel and the sole linear coefficient in the difference is

    2χ vᵀ Wp ⟨F†[p,F]⟩_f.

All such translations are available since B has full column rank on these directions. A bounded difference for both signs and all t forces every coefficient to vanish. Each component of F†[p,F] is a Hermitian multiplication operator. Localized f with arbitrary two-word polarization therefore give [p,F] = 0. In electric coordinates these commutators are the derivatives along B. The plane is connected, so F is constant.

### 2. Vary the initial circulation

A constant F preserves the kinetic term. Translate a fixed packet in the first word by t times the transverse projection of eₐ. Denote that projection by v. The remaining quadratic price difference is the transfer probability |F₂₁|² times the difference of the two electric potentials. Its coefficient of t is

    2χ J |F₂₁|² vᵀWR v.

Here WR preserves the transverse space and is strictly positive there. The live-link condition gives v ≠ 0. Boundedness forces F₂₁ = 0. Unitarity kills the reverse transfer as well. Multiplying by L on either side cannot restore it. Thus **a nonzero probability of charge transfer, even once, excludes this entire combination of assumptions**. No choice of the mass zero or of positive free-mode weights repairs it.

The argument uses the finite chart but an unbounded oscillator representation. It gives no uniform error bound for weak pulses on a restricted domain. A physical cutoff or a smaller set of preparable comparisons requires a new argument. The finite unit-pulse exclusion has its own domain above.

## Which assumption to test next

On a true bridge v = 0. With equal charges J = 0. The original measured motions on those domains remain available. The [simultaneous flow](RANGE.md) already gives a positive conservation control on a live link by relaxing the final-shear prescription. It has a distinguishing early signal at 6–20. Other open routes include an interaction contribution growing with field strength, work on a real controller, or changing the magnetic operation. These would each require a source derivation and an independent comparison. A conserved fixed-contact price would still have to handle switching work, calibration of rest energy and the measured response of a region before any gravitational inference.

# Which sign information arrives with one charge?

**One isolated transfer loses the relative phase at the receiving
charge detector. A second contact can convert that phase into
coherence between two charged positions.** This result concerns
the two positions on the guide. It supplies no independent spatial
spin degree of freedom at a fixed position.

[Experiment](reception.py) · [Unconditional rates](reception.json) ·
[Independent contraction](test_reception.py) · [Replay](README.md#replay)

## 2a · Restrict the receiver before assigning a spin

Use the [matched sign and gap experiment](gap.md#2a--does-the-negative-exchange-sign-select-a-different-mass)
on Level 4, seed 2026120113, release `20261203-electric-seams-v1`,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The four fields, strict preparation, exterior and waits agree with
that simulation. The relevant [electron test](../../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L699)
requires charge, spin, exchange and recoil to concern one signal.

D and C (1949 and 1951) hold lowers. B (1948) waits with a vacancy.
Prepare the upper on E (1938), A (1950), or a superposition on
those two seats with relative amplitude +1, −1, i or −i at A
against E. The four superpositions have the same sharp occupancies.
They use the occupancy pulses of the fork test. The receiving cell
itself holds the input before the contact. This tests local
conversion of a label into a charge reading.

Count one C–A contact, then three simultaneous C–D and A–E
contacts, then a second C–A contact. At counts 1, 4 and 5 from
the start use fresh copies. A and E accept one lower and one
vacancy, without identifying which seat in the interference trials.
Each report is a joint rate per launch. In the order of the receipt
the positive answers are

1. lower at A, vacancy at E,
2. lower at E, vacancy at A,
3. the positive exchange sign within those two alternatives,
4. the positive sign after a −i pulse on the lower at E.

Include the electric write in the exchange. No C or D result enters
the decoder. The sum of the first two rates is the acceptance rate.
Every other outcome contributes zero to the queried rate.

## What one contact can carry

The packed alternative has no lower in the receiving cell.
Transferring the lower when the upper starts at E leaves that
upper inside. When the upper starts at A the transfer sends it
outside. Only the latter input can pass. The holding contacts
preserve both cell inventories, so this conclusion holds after
any number of those visits. For any input density matrix ρ the
accepted output is ρ_AA times one fixed subnormalized position
state. It is reproducible by reading the input seat and preparing
the corresponding output. In particular all four superpositions
give identical rates. The claim is restricted to that detector.

## A test that can fail after the second contact

Let F map input operators in order (E,A) to accepted position
operators in order (A,E). For the four rates a,b,x,y the output
diagonals are a,b. Its lower-left entry is

    u = x−(a+b)/2 + i[y−(a+b)/2].

For the four superpositions let u₊, u₋, uᵢ, u₋ᵢ denote those
entries. The lower-left entry of F(|E⟩⟨A|) is

    z = (u₊−u₋ + i(uᵢ−u₋ᵢ))/2.

If a detector first measures the input and then prepares an
output from that classical result, F(X) = Σ tr(MⱼX) σⱼ with
positive effects and outputs. The matrix with blocks
F(|i⟩⟨j|) transposed inside each block is a sum of positive
products Mⱼᵀ ⊗ σⱼᵀ. Its first and last diagonal entries require

    D = a(E) b(A) − |z|² ≥ 0.

The unnormalized map permits losses. No division by a success
rate enters the test. Each reported rate has absolute allowance
10⁻⁹. Interval evaluation gives the enclosures below across all
four settings. The choice of three holding contacts and of this
minor uses exploratory calculations.

| Measurement | D |
|---|---:|
| One contact, with or without the hold | zero by the inventory argument |
| Second contact after three holds | −.00419 to −.00391 |
| First charge marked and both outcomes kept | .01149 to .01172 |
| Neutral exchange disabled during the hold | −.01961 to −.01953 |

A negative value excludes every measure-and-prepare account
of these accepted records under the stated input and detector
calibration. A positive value alone is inconclusive. The mark
separates the alternatives at the first contact. The changed
rule keeps the routing, alphabet, charged exchanges and writes.
It also eliminates the [odd reference energy](gap.md#2a--does-the-negative-exchange-sign-select-a-different-mass).
The negative witness thus survives removal of that energy shift.

There are only two accepted alternatives, and fixing the lower's
seat leaves just one. The instrument detects a quantum response
of charge position. A spin assignment would require an additional
response of the same weighed signal to a calibrated spatial turn.

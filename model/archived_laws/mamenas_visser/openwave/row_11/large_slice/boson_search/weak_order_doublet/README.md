# Can the archived collective weak turns carry a doublet?

On both marked gateways the receiver stays bright when two perpendicular half-turns of the common triplet frame are applied in opposite orders. A supplied weak doublet gives a wholly dark return under the two orders, for either input slot. This difference excludes every fixed linear doublet encoding in the compared common pair action. [Design](design.json) · [Executable](__main__.py) · [Observer receipt](receipt.json)

## Same receiver, two different measurements

Use the two scalar receivers at 6,396,871 on (2,10) and 7,961,450 on (3,8). The source-blocked replay preserves the original visit schedule and checks 6,344 archived comparison bits and 720 terminal detector bits. Keep the same 162 and 103 equal-clock appointments under the original and parked-source preparations. Read the rotational scalar on the separately calibrated collective clock. On independent copies of each pair, retain a reference arm and apply the same two weak turns in opposite orders. Compare the bright and dark outputs of the switch. [Source replay](../scalar_material_probe/README.md) · [Collective scalar clock](../collective_scalar_clock/README.md)

The marked gateway's count-four turn fixes one axis and its booked angle of 0.484861446476 radians. The first nonparallel booked centre axis fixes the perpendicular frame. The prior calibration tests the spin-one brackets and all three weights before constructing that frame. The order instrument uses exact half-turns about the two resulting perpendicular axes, supplied by extending that calibrated representation in angle. The archived formation supplies the chart, orbitals and matched clocks. It does not apply those full pulses or retain the coherent order switch. [Independent weak-axis calibration](../scalar_neutral_mixing/README.md)

For offered material $h$, the dark probability is the squared norm of $(U_x U_y-U_y U_x)h/2$. The two perpendicular half-turns of a real three-dimensional frame commute. Applying either turn on both ports preserves this equality on the entire pair, including coherently encoded and entangled pair inputs. A fixed change of coordinates or compression to an invariant code preserves the same order equality. Multiplying each turn by its own fixed central phase contributes the same sum of phases in both arms. A phase reference tied to the order of visits would be an extra operation.

| Receiver | Preparations in both arms | Dark counts on pair, either lab | Pair rows with a resolved dark count under deliberate 45° tilt | Scalar contrasts resolved by both labs |
| --- | ---: | ---: | ---: | ---: |
| 6,396,871 | 324 | 0 | 322 | 33 of 162 |
| 7,961,450 | 206 | 0 | 206 | 22 of 103 |

Each of two independent simulated laboratories uses 262,144 trials per setting. The simultaneous 99% probability margin is ±0.005145. The supplied doublet gives a dark click on every trial and the singlet on zero trials. The 45° tilt changes one axis before the two orderings are compared. Its positive dark count verifies the circuit's sensitivity to the native triplet order difference as well. The trace-scalar contrasts and the orientation comparison use the same booked appointments and separate preparations. A source-induced scalar difference does not change the order law.

## Finite representation implication

In the committed weak doublet, the rotations use Pauli generators divided by two. Their perpendicular half-turns are $-iσ_x$ and $-iσ_y$, and reversing their order multiplies the joint amplitude by −1. The control also gives the neutral responses 1 and 0.94236977 under the independently oriented equal and reversed weak and hypercharge pulses on the lower component. The finite electroweak theorem specifies that lower-component stabilizer for its declared doublet and coupling normalization. [Charged partner action](../../../../../../../../Lean/Screen/ChargedCurrentDictionary.lean) · [Electroweak doublet and stabilizer](../../../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean)

The finite encoding proof makes the separation independent of the selected physical preparation. A fixed linear map intertwining both weak turns would send the two opposite logical orders to the same hardware order. Their invertible logical product then forces the map to be zero. The theorem applies to the compared common action and any fixed code for it, including a tensor product of more such common integer-spin actions. A conditional encoding that changes when the order changes, or a source with its own nontrivial coherent phase reference, has to supply a separate reading. The neutral electroweak attachment and radial pole of the observed rotational scalar remain open. [Finite encoding proof](WeakOrder.lean)

From the RER root, reproduce the receipt and the encoding proof.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.weak_order_doublet
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/weak_order_doublet/WeakOrder.lean)
~~~

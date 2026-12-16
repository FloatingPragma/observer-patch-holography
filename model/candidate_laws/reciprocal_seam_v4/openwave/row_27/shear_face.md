# Can the free face signal distinguish the two shear arms?

**The first two nonzero replies have ratio 253/54 on both arms under independent operation.** The face comparison is a simulated follow-up on registered wiring. There is no recorded joint run with the [shear preparation](../consensus/shear_source.md).

[Extract and controls](shear_face.py) · [Receipt](shear_face.json) · [Checks](test_shear_face.py)

## 2a · Two replies from one pulse

Use release `20261203-electric-seams-v1`, Level 202 r13952, shot zero, seed 2026120202. The [receipt](shear_face.json) pins the checked manifest and the SHA-256 of `research/carrier_motion/angular_pulses.json`. That table and the Collider copy agree byte for byte. Aperture 0 includes observer 0 at (1597151118, slot 0). The disjoint receiving team 3 includes (1597150786, slot 0). With matter parked, use opposite pilot circulations and half their signed difference on each team. The comparison uses area-normalized cumulative replies, initial value at index zero and one free update per matched continuing write. At indices 2,3 the receipt gives (.008729713,.040900324) in either direction.

An independent extraction used the adjacent faces in the mounted material tables. Starting at each representative dart, follow the reverse port and advance one slot cyclically, also including the reversed dart across a non-seam. Count six darts per area unit. Cancel opposite boundaries and count the shared sides. The code retains both teams and all their neighbours, with one identifying dart per face. Its local indices 0,1 are aperture teams 0,3. Only sides between the two neighbour sets can complete a three-edge path.

For the [free step](../../../reciprocal_seam/SPEC.md), let L be the face Laplacian with these multiplicities, A the diagonal areas, H=A⁻¹ᐟ²LA⁻¹ᐟ²/9. The integrated reply has X₋₁=0, X₀=I and Xₙ₊₁=(2I−H)Xₙ−Xₙ₋₁. The cross entries of I and H vanish. The two entries are H² and 6H²−H³. There is one intermediate face of area two with side multiplicities 1,2. Thus (H²)₁₀=1/(81√2). Including diagonal waits gives (H³)₁₀/(H²)₁₀=71/54. Both predictions round to the observed numerators.

## 2b · What comparison would test a source response?

The [registered exchange](../../SPEC.md#the-local-comparison) changes the electric link by the charge difference. For vacancy and 4 both charges vanish. For 1 and 2 both are one third. Within either implementation, keep every mark, parked reference, auxiliary and route in that alphabet with a common exterior. The link readings stay fixed under every such exchange. The electric price contributes only a common phase at fixed contacts. The test changes the launch to a charged mark on vacancies to break this condition.

To combine the two experiments, supply independent face and guide preparations, a fixed face schedule, matched clocks, unchanged apertures and no field-dependent routing, shared feedback or postselection. Each guide operation then acts on the guide alone and the free update acts on the face record alone. This factorization also holds if the two guide banks share their hidden sign. The specified isolated tree release has no simultaneous transverse radiation step. Independent operation is a control, with no demonstration that these guide banks are physically located at the two faces. The charged [seven-holder comparison](../row_26/seven_echo.md) switches to a stopped field readout on another preparation.

On matched copies verify the nonzero signed shear comparison and its erased-sign null. For each shear arm s take the opposite-pilot half difference vₛ at both indices. With a fixed linear face transfer, a pilot-independent background cancels and each vector is proportional to the same pair. Thus det(v₊,v₋)=0 even for different constant gains. A one-index delay gives a nonzero determinant. So does a supplied change of .001 only in the second response before doubling the minus gain, giving 1.7459426×10⁻⁵. A failure would require checking the detector and appointments before inferring any change of the light front. A pass on two indices alone cannot certify a whole cone.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$m.shear_face"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_shear_face"
~~~

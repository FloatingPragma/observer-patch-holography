# Three outside readings recover a Level 202 launch

**Three exterior receivers can reconstruct observer 0’s signed winding counts from the first free comparison after preparation.** Every nonzero combination changes at least one of their readings. This persists on every completion of the surveyed ports under the registered face rule. It excludes an autonomous step on the three incident electric circuits and gives a lower bound on the [extra magnetic cost](../README.md#do-the-three-readings-evolve-on-their-own).

[Exact returns and input hashes](record.json) · [Replay](read.py) · [Winding and controls](test_local.py) · [SHA-256 manifest](SHA256SUMS)

## The comparison

At observer 0 (1597151118), the three oriented circuits 1, 2 and 5 have 6, 6 and 18 seams. Their c2 weights are 1, 1 and 5. Use the [balanced preparation](../../central_capacity/README.md) with one −3 stock at home and three +1 spectators off all rims. Book full exchanges around each circuit in order. Every turn restores all stocks. Compare with a parked copy, with equal magnetic preparation, and divide electric differences by three. The tests execute these writes for the blank, each positive turn and the mixed counts ±(1,−2,3).

Write X for the three signed incidence columns. Counts u prepare the electric difference Xu. After one [c2 field step under schedule c3](../../../../SPEC.md#declared-construction), each receiver compares the outward reading at the lower address with the sign reversed at its peer. The paired observers pool their reports later. The preparation and collection each take separate operations. These are exact simulated comparisons on archived enrolments. The commissioning, common reference and appointment are supplied.

| Receiving seam | Unit turn on 1 | On 2 | On 5 |
| --- | ---: | ---: | ---: |
| 1597150338 to 1597150339 | 0 | 0 | −1/18 |
| 1597150784 to 1597150787 | 1/18 | 0 | 1/9 |
| 1597150788 to 1597151112 | 2/27 | −1/54 | −1/18 |

Select fully witnessed exterior seams in address order whenever their row increases rank. The table R has determinant 1/17496. All three launch readings there are zero. Their next readings Ru determine u. The maximum absolute row sum of R⁻¹ is 324, so at least one reading has magnitude ≥ ‖u‖∞/324. For integer turns the largest absolute signal is at least **1/54** whenever a count is nonzero. Indeed 54R is integral and invertible over the rationals. One turn on circuit 2 attains the bound. Absolute errors below 1/108 per receiver would allow rounding to this grid. No physical noise floor has been established. Uniform magnetic response throughout the exterior at the same exterior flux gives three zeros.

## Why completion cannot change these numbers

The [port survey](../../quantum_words/survey.py) walks the face permutation forwards, joining both sides of omitted gateways. For each of the 15 columns in the receipt, replay starts on a signed edge and traces the inverse permutation and every omitted mate. Each endpoint has a recorded enrolled path to observer 0. The closed sets of directed slots are pairwise disjoint. Their corner counts and signed boundaries agree exactly with the forward survey. A finite permutation orbit is closed in both directions, and crossing an omitted gateway is an involution. An additional merge would therefore change a recorded slot. Every launch seam already has both opposite incidences, as does every receiving seam. These checks cover completions preserving the reciprocal slots, rotation, enrolment and c2 rule.

Let C be the full incidence and A the diagonal matrix of corner counts divided by six. Put M = XᵀC and G = XᵀX. The first magnetic difference is −A⁻¹Mᵀu/3 and the electric difference becomes Xu − CA⁻¹Mᵀu/9. Only eleven outside columns touch X. All other outside columns of M vanish. The receipt gives the three signed entries for each column and also checks the first three rim returns against the [staggered step reader](../../operational_endpoint/read.py).

Those eleven contacts have weight 17. Face 8 contributes another 2 with zero contact, so the exterior weight w is at least 19. Write T = Σⱼ MⱼMⱼᵀ/Aⱼ over exterior columns and b = G1 = (4,2,14)ᵀ. The exterior flux is bᵀu/3. Subtracting the uniform minimum at fixed flux from the magnetic contribution Σⱼ Aⱼ B′ⱼ²/2 gives

    excess = uᵀ(T − bbᵀ/w)u / 18 ≥ uᵀ(T − bbᵀ/19)u / 18.

The lower matrix has positive leading minors 227/114, 269/228 and 4235/456. This concerns one contribution to the energy. The full conserved quadratic form also contains electric and mixed terms. The comparison leaves long-time effective propagation, proper distance and the cosmological strength open.

## Replay

The two nested cuts of release `20261203-electric-seams-v1` reproduced the same 378 port rows. The [receipt](record.json) lists both manifest digests. Mounted replay checks those manifests, geometry, array lengths and selected records. From RER run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/redistribution/local
m=model.candidate_laws.reciprocal_seam.openwave.row_28.redistribution.local.read
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3 -B -m "$m"
python3 -B -m pytest -q -p no:cacheprovider "$d"
# Optional mounted replay
python3 -B -m "$m" --mounted "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
~~~

# Which observer can calibrate the interior of a surveyed face?

Observer 13 can collect three transverse ranges from stations 10, 15 and 33. Each gives two journal versions. A fresh radial challenge and its reciprocal give one version between 13 and each of those three stations. In a static Euclidean fit the transverse triangle has area √3, but the radial readings would place 13 at **squared height −1/3** above its plane. Every point in the plane equidistant from all three vertices is already at least 2/√3 versions from each vertex. Multiplying all durations by a common clock conversion preserves the inconsistency. These observations measure the scheduled relay. A different instrument could survey proper distance in a curved continuum. [Original aperture](../row_27/BUNDLE_APERTURE.md) · [Six reciprocal ranges for each shell](interior-ruler.json)

We searched for a fourth station whose three independent reciprocal ranges place it **inside** a triangulated face, where its physical clock could sample the interior. Every comparison includes six ranges. We used integer Gram determinants, checked the fourth station's squared height and required three positive barycentric weights for a strict interior. Both challenge directions had to return, with equal half-durations, from the stations' specified local launch versions. We replayed the complete survey on all four source preparations. [Executable](interior_ruler.py) · [Native source records](boundary-survey-records.npz)

| Local launch | Complete face/fourth-station comparisons | Fitted outside the face plane with positive height squared | Coplanar outside the face | Negative height squared | Inside the face |
|---|---:|---:|---:|---:|---:|
| First reception of observer 13's reading | 700 | 68 | 4 | 628 | 0 |
| Each station's version zero | 41,356 | 7,404 | 108 | 33,844 | 0 |

The counts use one comparison per face and fourth station. Several comparisons reuse stations. The counts agree across the four source words. The search covers the two specified launch policies and the flat optical triangle fit. [Full census](interior-ruler.json)

## A proper-volume comparison that these clocks miss

Give a finite stationary survey its strongest optical interpretation and an exact radial proper ruler from the centre to every station. In the static metric \(g=\Omega(r)^2(-dt^2+dr^2+r^2d\omega^2)\), use two compact radial profiles below the nearest noncentral station. Their integrals cancel, so all surveyed radial proper lengths agree. All station clock rates and all null travel times and paths agree. The spatial volume density is \(\Omega^3 r^2\), and the area of a radial sphere is \(4\pi\Omega^2r^2\). Adjust its radius separately in each geometry to enclose exactly \(4\pi/3\) proper volume. The spherical surfaces are genuine geodesic-ball boundaries because radial paths from the regular centre minimize spatial length. The three resulting area ratios to the flat comparison are **0.99958916, 1 and 1.00040042**. [Exact profiles and integrated volumes](interior-ruler.json)

The ambiguity also affects the coefficient in the small-ball theorem. Choose the central profile with \(\Omega(r)=1+e r^2/a^2+O(r^4)\). At fixed volume \(4\pi\ell^3/3\) the near-centre area ratio is \(1+4e\ell^2/(5a^2)+O(\ell^4)\). Each fixed profile therefore has its own limiting coefficient. These are kinematic calibrator controls. Whether a particular geometry satisfies the field equation on the v3 source requires the independent stress and stationarity premises. [Proper rest-slice instrument](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2235)

A clock placed at \(r=a/\sqrt7\) discriminates these three declared profiles by comparison with the centre. The proper volume enclosed by a held-out optical radius of 1/2 supplies an independent check. In a general static region, clocks distributed over a surveyed optical region can measure its relative lapse. Its square converts optical area density to proper area density on a common surface, and its cube converts optical to proper volume density in three spatial dimensions. Identifying the geodesic rest slice and bounding interpolation errors between clocks remain part of that calibration. [Control predictions](interior-ruler.json) · [Independent shell-volume method](shell_volume.py)

Run `python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.interior_ruler --verify` from the RER checkout with NumPy and SymPy.

## A booked relay on the 320-observer preparation

At Level 2 we used the four registered orientations of seams 0–64 and 1–12, with the same entropy reader 13. This is a separately registered preparation at the larger level. The base vertices were the sixteen stations receiving 13's reading through version three. All 317 reachable stations were candidates for a fourth face range or fifth tetrahedron range. Each face test required six reciprocal distances and each tetrahedron test ten. We recovered each of the four journal digests and re-executed the native material and clock booking on those same preparations. [Deposited booking records](level2-clock-rows.npz) · [Range and clock measurements](level2-interior-clock.json)

| Local launch | Complete face tests | Complete tetrahedron tests | Exact strictly interior placements |
|---|---:|---:|---:|
| First reception of 13's reading | 5,731 | 3,842 | 0 |
| Each station's version zero | 10,315 | 6,713 | 0 |

Station **5** is a concrete instrument location. It received 13's record at version one and had a native terminal hand booking in all four words. A separate stationary Ramsey hand at 5 was given one pulse per productive local version. It resolved all 24 appointments from zero through 23, with maximum error **0.035 pulse** on 65,536 preparations per quadrature per appointment. Its commanded frequency measures the relay's local journal interval. A calibrated freely evolving hand transported with a material probe would provide a different clock comparison. [Relay readings and source scope](level2-interior-clock.json)

We looked for booked relays whose fitted positions are robustly interior in barycentric terms, requiring every projected weight to be at least one tenth. Station 5 sits close to such a fit for face **2–4–9**. Its measured half-returns to the vertices were **5, 2 and 4**. The interior planar projection needs **5.00727, 2.01810 and 4.00908**. For tetrahedron **4–8–9–97**, its measured values were **2, 4, 4 and 3**. The interior fit needs **2.07885, 4.04000, 4.04000 and 3.05313**. These figures describe a particular projected location with the outer ranges fixed. The observed challenge durations are exact integers; closeness in the optical fit supplies a target for a finer independent physical range measurement. The Ramsey counting error applies to the added clock and supplies no error allowance for replacing measured distances by projected ones. [Search and projected-range calculation](level2_interior_clock.py)

Run `python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.level2_interior_clock --verify` from the RER checkout. Add `--acquire` to regenerate the native material rows; `--tables PATH` reuses the verified production calibration table.

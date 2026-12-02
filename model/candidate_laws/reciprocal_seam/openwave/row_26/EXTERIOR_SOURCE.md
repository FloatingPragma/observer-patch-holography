# What changes outside a switched material source?

**Reciprocal Seam v3, complete 80-observer sphere, seed 2026120113.** Each observer took a turn as the source. Other observers reported the inserted inventory at every distance reached by the journal. Some also reported a different local material transfer. The transfers affected by a single source switched within two enrolled hops of that source.

## The measurement

The two preparations seal either zero or two units at the source. Every other initial load, ballot, enrollment, analyzer, and random draw is held fixed. A second comparison moves the two units between the source and the most distant observer by first recorded arrival, breaking ties by the smallest address. All 80 locations are tested in each design. Each preparation executes the native material kernel and v3 journal propagation through the seal of every observer. The unmodified preparation reproduces the released sphere byte for byte. The following counts describe matched records on one fixed sphere and seed. They include repeated receivers and routes. [Observation deposit](exterior-source-observations.npz) · [Per-source results](exterior-source-probe.json)

| Observation | Single source | Fixed total, distant counter-source |
| --- | ---: | ---: |
| Source–receiver comparisons reporting the changed source preparation | 6,400 / 6,400 | 6,400 / 6,400 |
| Local inventory changes verified from two-ended transfer receipts | 12,800 / 12,800 | 12,800 / 12,800 |
| Added or removed directed transfers with both endpoints outside the switched sources | 12 | 23 |
| Such changes one / two enrolled hops from the nearest switched site | 10 / 2 | 19 / 4 |
| Exterior observers whose settled inventory changed | 55 | 95 |
| Exterior observers whose terminal clock booking changed | 24 | 42 |
| Changed hand quadrature among identically booked and staged exterior comparisons | 0 / 1,093 | 0 / 1,076 |
| Changed independent report among all distinct exterior receiver–origin pairs | 0 / 492,960 | 0 / 480,480 |
| Changed independent report among those passing through the tested center | 0 / 32,900 | 0 / 32,883 |

A transfer contributes one unit when a pair of observers agree they read two and zero and their strict service is accepted. The orientation comes from the two receipt words. For each observer, summing its incoming units and subtracting its outgoing units reproduces its independently recorded settled load minus its preparation. Summing this identity over a region cancels internal seams and gives its net boundary flux. This discharges **local conservation of this measured integer inventory** on the tested preparations. Einstein premise G3 asks for conservation of the independently normalized stress of the material. Identifying this inventory and its flow with an energy and momentum tensor would require further evidence. [Reciprocal receipt reader](exterior_source_probe.py) · [Einstein premises G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)

Writing \(J_{ij}=1\) for a corroborated transfer from observer \(i\) to \(j\), the local comparison and its regional sum are

\[
 n_i^{\rm seal}-n_i^{\rm preparation}=\sum_j(J_{ji}-J_{ij}),\qquad
 \sum_{i\in B}(n_i^{\rm seal}-n_i^{\rm preparation})
  =\sum_{i\in B,\,j\notin B}(J_{ji}-J_{ij}).
\]

The second equality holds for any finite observer set \(B\) because every interior transfer occurs once with each sign. The shell test uses the negative of the rightmost sum for net outward flux.

## One changed service and an independent transit

With source 8 prepared vacant, observers 10 and 11 recorded a transfer from 10 to 11. With source 8 double, observers recorded 8 to 11 and 10 to 13. The displacement of the second service is visible entirely in pairs' own receipts. Independently, observer 55 received origin 12's report at version 12. Its supplier chain, read from origin to destination, was 12–16–0–4–8–11–10–36–74–75–73–53–55 on both preparations. Receiver 55 recorded word 200 both times. Changing the source changed which nearby donors found available partners while this third observer's signal crossed the same seams at the same recorded versions. [Source 8 and its fixed-total control](exterior-source-probe.json)

## Does this transferred material supply the Newtonian field?

For receiver-defined sets of radius at most k enrolled hops, we computed the net outward transfer across their boundaries separately in each preparation. The rule for a strict write takes two and zero to one and one. A participant can take part in at most one strict write during the material settlement, because all subsequent strict writes require a sharp zero or two. This permits the change of partner at 10. It supplies no three successive free positions of that same material carrier from which to measure its acceleration. At the source cut the net outward flux changed in 45 of 80 interventions. It changed on 10 of 80 one-hop cuts, two of 80 two-hop cuts, and zero of 658 nontrivial cuts at three or more enrolled hops. All observers recorded the extra two source units. Of the twelve exterior transfer changes in the single-source comparison, seven add an outward transfer and five remove an inward transfer. These observations exclude this **source-switched, time-integrated sharp-inventory flux** as a nonzero conserved exterior gravitational flux on these cuts. They leave other observables and propagation scales open. [Shell counts and contrasts](exterior-source-probe.json)

The finite shell theorem gives a quantitative way to identify the required new measurement. Given a radial strength with a nonzero source normalization on every proper shell, its product with shell area obeys

\[
F(r)\,4\pi r^2=q,\qquad F(r)=\frac{q}{4\pi r^2}.
\]

For ordinary attractive acceleration, the sign is inward and the normalization is fixed by the source mass and Newton coupling. The flux calculation tested a concrete candidate for the left side. Calibrated proper radii, an independent freely responding probe or the complete regional Einstein premises, and a coupling connecting the independently measured material to the same response remain necessary to claim row 26. The previously ranged coherent guide uses an additional exchange operation and has a separate instrument calibration. For its selected native source 5, receivers 7 and 64 acquired the changed sharp fact at versions 1 and 7 respectively under both preparations. Neither receiver booked a terminal clock in either arm. These data cannot turn the two guide distances into a gravitational strength measurement. [Lean shell normalization and inverse-square theorem](../../../../../Lean/Geometry/InverseSquareShellLaw.lean) · [Guide preparations and calibration](../../v3/spacetime/radial-acquisition.json) · [Fixed-volume ranging](README.md)

## Replay

The result-level replay uses Python 3 and NumPy. Run the following in this directory. It reads the original observer outputs, checks transfer orientations and local conservation, traces each certified supplier chain, and reconstructs every comparison in the JSON receipt.

```sh
python3 exterior_source_probe.py --audit
```

The native regeneration also needs a C++17 compiler and the experiment's existing model dependencies. Run from the root of reverse-engineering-reality. The command can build the production response table or reuse it through the optional checksum-verified `--tables` argument.

```sh
python3 -m model.candidate_laws.reciprocal_seam.openwave.row_26.exterior_source_probe --verify
```

The NPZ holds the full material rows, named first receipts and productive update counts for every intervention, the released baseline, adjacency and reciprocal slots, and the two sensitivity controls. Record counts are exact for these coupled random draws. The two-quadrature material hands are binary detectors and the journal's discrete ingress slot is a coarse direction. A finer physical signal requires a calibrated readout on the same preparations. [Independent clock and transit analysis for row 27](../row_27/README.md)

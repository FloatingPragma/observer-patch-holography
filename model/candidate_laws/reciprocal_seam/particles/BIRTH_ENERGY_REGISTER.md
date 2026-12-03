# A compact-stock balance for every indexed birth

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../coupled/ELECTRIC_READERS.md)

We ran a fresh two-arm balance at **621,942** signed source events at Level 13 and in the Level 202 slice. Their complete components cover **568,153** distinct footprints. Every eligible scene supports a weak stock with a 43-unit compact gap. The balance weighs the identified stock in a declared vacant chamber. An entire contour can contain several such births and have additional internal correlations and binding energy. [Per-source detector counts](birth-energy-register.csv.gz) · [Board summaries](birth-energy-register.json) · [Executable](birth_energy_register.py)

| Board | Complete footprints | Indexed births, including supplemental | Median seam energy | Median independent phase gap |
|---|---:|---:|---:|---:|
| Level 13 | 39,823 | 43,806 | 43.00014 | 42.99950 |
| Level 202 | 528,330 | 578,136 | 42.99986 | 42.99922 |

The participants’ signed enrollment words identify the originally vacant receiving station and its partner. On replicas of that indexed strict birth, a donor-side upper weak measurement heralds lower at the receiving station with probability one half. An inward swap followed by the registered compact projector succeeds with probability one third. The source certificate includes the two reciprocal enrollments, signed contrast, frame, gateway and inward port. Every prepared compact mode has zero amplitude on all three gateway mouths. The occupied stock has five occupied–vacant contrast bonds and internal exchange eigenvalue three. On these preparations the total local gap is $5\times8+3=43$. [Native descriptor and geometric certificate](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/docs/LSS/data/catalogue-birth-coverage.json) · [Two birth experiments](../openwave/row_02/COMPACT_LEPTON_TAG.md)

The two assays share a preparation. One arm reads a uniformly chosen internal antisymmetric exchange and all sharp occupations. The other arm compares controlled exposure of the same stock against an idle reference at $1/32$ exchange units, using independent real and imaginary clicks. We used 262,144 simulated preparation attempts for each indexed birth, drew accepted cohorts and their clicks from the local projector probabilities, and retained each sufficient count. The largest simultaneous 99% sampling bound on the seam energy is 0.627 units across all 621,942 rows. Uniformity across shape classes here follows from the prepared orbital and the symmetry of its energy meter. A different freely propagating composite would need its own preparation, receiver and momentum test. [Local inertia on the same source index](LOCAL_GUIDE_REGISTER.md) · [Per-footprint census](mass-census.csv.gz)

Run from the RER root with the sibling collider checkout.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.particles.birth_energy_register --verify
```

# Adjacent field pairs reach the opposite pickup at a later aperture

Extending the ordinary held histories to 64 appointments preserves all **984,064 comparison bits per live source polarity**. Source removal reproduces the **49,152 receiver terminal bits**, and every staged local reserve audit gives zero corrected ordinary work. The supplied six-pair field action does deliver delayed opposite work. Its pickup gain rises from **5.10 × 10⁻²³** model energy units at step 11 to **3.59 × 10⁻⁷** at step 48. The supplied spanning action already resolves opposite pickup work at step 11. [Design](DESIGN.md) · [Exact trajectories and observer records](records.json)

## Keep the complete ordinary history

Start with the formed marked stock at row 7,961,447 port 10, the adjacent cold marked pickup at row 7,961,450 port 8, and the held opposite address at row 7,961,437 port 0. The archive replay checks 29,760 comparison bits and 2,880 terminal bits. On each of sixteen held dates keep both twenty-appointment records exactly, including the internal comparison hash. Continue the same ordinary schedule through appointment 64 with independent future draws. At each start apply opposite, local energy-preserving phase changes inside the comparator margin measured on the extended replay. Both arms book their comparisons live. The receiver also runs a separate source-removed control driven only by the complete recorded counts. [Archived prefix, margin and finite transcript support](../native_field_aperture/README.md)

The paired banks resolve a source quadrature difference in **57, 57, 60, 58 and 60 of 64** cases at the five held apertures. The pickup resolves zero differences at each aperture and has identical exact probabilities. The phase pair and source-removed control agree on all receiver terminal bits. The opposite owner remains outside the active source component of the ordinary material law. The paired local reserve meters register no corrected source loss or pickup gain in the ordinary arm at either address. [Local phase and reserve records](records.json) · [Ordinary product work](../coherent_gateway_history/CoherentGateway.lean)

## Compare the delayed transfers

Use cold pickup apertures at field steps **11, 20, 32, 48 and 64** on separate releases, with a step of one quarter model time unit. Separate signed face probes read the source and receiver. For a positive launch the source debits half a model energy unit. Reverse launches reverse both signed boundary readings and retain their pickup gain. An independent floating-point field replay checks the exact rational flux and midpoint at each held step. Exact row-sum bounds put all three actions below the staggered stability ceiling of four. The load's own outgoing field and pickup measurements account for the initial debit at each aperture. [Exact field scaling and work budget](DelayedField.lean)

- With **local triangles**, the cold pickups receive exactly zero. The field keeps the full source debit in its residue.
- With **six adjacent owner pairs**, the first exact cold-pickup midpoint appears at step **4** near and step **10** opposite. The first signed face flux appears at steps **5** and **11**. Opposite pickup work at the five held apertures is **5.10 × 10⁻²³**, **4.47 × 10⁻¹⁴**, **1.08 × 10⁻¹⁰**, **3.59 × 10⁻⁷** and **1.56 × 10⁻⁷** model units. The exact response falls between the last two apertures. Each pickup reads a fresh release at its designated time.
- With the **spanning face**, both exact midpoints appear at step **2**. Opposite pickup work at step 11 is **8.07 × 10⁻⁶** model units. That same aperture gives a matched transfer on the formed source in both station banks. [Prior adjacent and spanning field calibrations](../native_field_aperture/README.md)

The joined calorimetry enrolls the known one-rung component of each formed release. Each station samples 34,359,738,368 starts per arm and aperture from the calibrated outcome law. The six-pair opposite receiver records no matched arrivals at steps 11 and 20, then **6 and 2** at step 32, **10,295 and 10,344** at step 48, and **4,388 and 4,491** at step 64 across the two stations. The two ordinary local reserves and the residual field are recorded separately. Both source-removed field controls and the ordinary material arm give zero matched arrivals throughout. Positive delayed work establishes an operational support premise for the supplied adjacent-pair action. [Complete signed work, gain and field residue](records.json) · [Separate reserve correction](../source_removed_field/FieldRemoval.lean)

Fresh reciprocal key readings give one booked offer near and seven opposite. The independent material marker means are **1.99299 / 2.00484** and **14.00794 / 13.98978** half-return offers. These are distinct from the staggered field clock. The time of a calibrated pickup response and the independently measured contact range remain available to test an independently specified physical clock and length conversion. OW-20 remains Partial pending a native field coupling and physical range calibration. [Independent timing instrument](../relay_cut/README.md)

From the RER root, verify the native continuation, field trajectories and joined work books.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_20.delayed_field_apertures
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_20/delayed_field_apertures/DelayedField.lean)
```

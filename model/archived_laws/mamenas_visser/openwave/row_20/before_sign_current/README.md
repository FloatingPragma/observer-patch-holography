# The signed response depends on the pre-commit phase reference

Before a fresh sharp SWAP sign, a supplied partial phase read gives a **0.6-magnitude tagged boundary current** on the admitted one-rung sector. The same releases give **half a rung of mean pickup**, and the current averages to zero without the auxiliary read. A quarter-turn of the pointer's unobserved relative phase moves the signed response from Y to X while leaving every original sharp sign probability unchanged. The native published signs therefore do not determine this pre-commit current. [Design](DESIGN.md) · [Complete joint outcome record](records.json)

## Hold the ordinary booking and clock

The adjacent marked owners at 7,961,447 and 7,961,450 use their authenticated reference seam (1,8), with a gap of 0.278843 radians per reference visit. This archive replay checks 29,760 original comparison bits and 2,880 terminal bits. Use both held 64-book forward ordinary words from each of the sixteen formed-source preparations as the fixed history in both emitter directions. The two local occupation pointers and the two-end current meter read the same admitted one-rung release. Ground and two-rung refusals remain in the record. Independently checked sharp reserve meters account for the local post-comparison turns at all nine possible posted counts. [Joint current and local work apparatus](../joint_current_aperture/README.md)

The declared pre-commit attachment places the two SWAP projector outputs in orthogonal pointer records. Multiplying one branch by a phase leaves its sharp sign effect unchanged. The replay verifies this on a complete Hermitian basis of the one-rung sector. Comparing the pointer in a second basis tests interference between the branches. The partial read has strength 3/5, and the two independent weak occupation readings leave a current gain of 16/25. Correcting that calibrated gain gives the same-release current statistic. Local energy readings give the mean debit and pickup, with their total fixed at one rung throughout the admitted sector. The weak pointers do not supply joint sharp occupation and current. [Finite sign, phase and commitment identities](BeforeSignCurrent.lean)

## What the different sign records establish

- **Ordinary separate delivery** gives zero corrected pickup and zero signed response. Keeping the comparison's material output while tracing its auxiliary pointer gives half mean delivery and zero signed response. A fresh sharp retained sign also gives zero signed response.
- **Partial Y before commitment** gives a tag-current correlation of **−0.6 forward** and **+0.6 reciprocal**, with mean pickup **0.5 rung**. Reversing the Y reference reverses the correlation. A partial X read gives zero tagged current and separates the two conditional mean pickups into **0.2 and 0.8** rung. Pooling either pair of auxiliary outcomes gives zero mean current.
- **Quarter-turn of the coherent pointer phase** makes the Y current zero and gives an X-tagged correlation of **+0.6 forward** and **−0.6 reciprocal**. It leaves the initial sharp sign law unchanged.
- **Fresh sharp commitment after the partial read** removes the tagged current. Reading the old register after the partial Y operation retains the tagged current, but gives the wrong sign on **10%** of either independently prepared parity reference. The fresh parity read has zero such error.
- **Supplied coherent exchange** gives unconditional signed current **+1 or −1** at the same mean pickup, and source inversion reverses it. The source-removed control gives no admitted output. [All outcome bins and controls](records.json)

Each arm preserves the same held ordinary word at immediate release and after three idle visits. The tag-current response first appears at **appointment 1** or **4**, respectively, and the later stop at 7 retains it on the same conditional aperture. Independently timed marked clock copies at the two owners read an additional **0.83273–0.83626 radians** between stops 1 and 4 across both banks. The three calibrated reference turns give 0.83653 radians. The clock readings are local calibrated visits. The model has no verified physical length conversion on this route. [Prior independently ranged clocks](../retained_boundary_delay/README.md) · [Two local dwell banks](records.json)

The probabilities above follow from the finite instrument. The receipt keeps seeded multinomial draws from those probabilities, including the phase tags, later signs and both occupation pointers. At the delayed aperture, the sampled same-release tagged current agrees with the finite value within 0.003 in every calibrated partial phase arm. That sampling checks the decoder. A native choice of coherent pointer phase remains open, along with the elementary electric source, the physical distance and the static potential. This local result leaves OW-20 Partial. The [public M10 cell](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L456) remains untested in-platform at the recorded revision.

From the RER root, verify the finite comparison and its archived receipts.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_20.before_sign_current
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_20/before_sign_current/BeforeSignCurrent.lean)
```

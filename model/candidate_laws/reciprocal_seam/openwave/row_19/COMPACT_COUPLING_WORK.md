# Reversible work on an individually heralded compact mode

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../coupled/ELECTRIC_READERS.md)

Observers can detect where the exchange energy of one compact excitation responds to a controlled change. On each of two indexed Level 13 formations, lowering the strengths of the **30 internal seams of its occupied cell** from 1 to 3/4 lowered its exchange energy from 3 to 2¼. Reversing the operation restored ¾ unit. Lowering the strengths of its **three external gateway seams** gave zero work. Independently prepared ordinary stocks at the gateways did respond to that control. [Calibrations, full cycles and shot counts](compact-coupling-work.json)

## Which excitation was measured

At native ranks 8 and 10, observers recorded two separate strict births. The collider replay used their indexed port frames, re-prepared each birth singlet, applied the registered partner swap, and selected the partner compact outcome. The observed partner classifications numbered 5,433 and 5,398 out of 32,768 preparations. Reading the exact projector column for the swapped port recovers the same compact vector stored with that birth. A separate source swap can instead place a compact excitation in the **other** cell. This controls for an equal-energy excitation absent from the cell whose coupling we vary. A uniform equal-stock control supplies a zero-energy branch. The results below are conditional on each prepared outcome. [Birth index and original classification counts](level13-collider.json)

## Three readings on the same branch

Let \(D_{ab}=(|a\rangle-|b\rangle)(\langle a|-\langle b|)/2\) be the collider's exchange projector on seam \(ab\), and \(H=\sum w_{ab}D_{ab}\). The instrument measures one of the two outcomes of an exchange projection. Seams in each disjoint group can be read as one binary test in the single-excitation sector. We accumulated 65,536 simulated readings on each of seven such groups. A separate clock superposes exposure to a chosen generator with a reference, then reads two quadratures. We sampled its two pointers on independent copies at five equally spaced exposures and recovered the phase slope. Both instruments were run on the original collider WASM. The varied coupling is a newly supplied control. [Work and clock implementation](compact_coupling_work.mjs)

| Partner observer | Internal generator, seam readout | Internal generator, clock | External generator, seam readout | External generator, clock |
|---|---:|---:|---:|---:|
| 1014049 | 2.9991 | 3.0020 | 0 | 0.0064 |
| 1014051 | 2.9973 | 3.0044 | 0 | 0.0097 |

Under independent Bernoulli shot sampling, simultaneous 99% error bounds are 0.07135 for the summed seam readout and 0.05767 for the phase slope. Each stream is deterministically seeded for reproduction. Whole-graph seam energies measured separately at full and reduced internal strength gave outward work −0.75089 and −0.74307 at ranks 8 and 10. The independently repeated endpoint clocks gave −0.75260 and −0.75712. The sum of the two endpoint error bounds applies to each difference. At a single occupied gateway port, the internal reference readings were 2.5047 and 2.5013. Its external readings were 0.4990 and 0.5009, agreeing with the ordinary calibrations 5/2 and 1/2. [Endpoint measurements and positive controls](compact-coupling-work.json)

For the selected partner vector \(v\), the integer projector columns give the exact finite identities

\[
\left(\sum_{\mathrm{partner\ internal}}D_e\right)v=3v,\qquad
\left(\sum_{\mathrm{partner\ gateway}}D_e\right)v=0,\qquad
\left(\sum_{\mathrm{all\ other}}D_e\right)v=0.
\]

The exchange Hamiltonian with partner internal gain \(\lambda\) and gateway gain \(\mu\) consequently gives \(H(\lambda,\mu)v=3\lambda v\). Along any such gain history the occupied ray is identical and its acquired phase is \(-3\int\lambda\,dt\). For this stationary branch the reversible work **on** the mode is \(3\,d\lambda\). The work exerted on the controller has the opposite sign. The antinode is internal. The three gateways have zero mode amplitude, giving zero derivative with respect to \(\mu\). [Integer checks and original port geometry](compact_coupling_work.mjs)

We ramped each gain down and back in steps of 1/32 with short and four-times-longer dwells. At every setting we propagated the complex preparation using the native engine and checked its overlap with the original ray. The simulated support holds 1/32-unit entries. Its pointer is 128 initially, rises to 152 on the occupied internal downward stroke, and returns to 128. The sum of its energy and the independently computed full native material energy is conserved. This support is a supplied reversible ledger for the controlled Hamiltonian. Its numerical stroke is fixed by the independently derived eigenvalue. The matching and clock counts above measure that eigenvalue separately. The equal-energy excitation in the other cell kept the pointer at 128 on both actuators. [Both dwell times, gateway cycles and matched absent controls](compact-coupling-work.json)

This identifies a stationary **generalized force conjugate to exchange strength** in collider units. A hydrostatic pressure comparison needs the proper-volume dependence of these strengths and the other physical boundary and material terms. For example, if experiments establish \(\lambda(V)\) with all other Hamiltonian parameters fixed along the same physical strain, this branch contributes \(-3\,d\lambda/dV\) to pressure in the chosen energy units. A proof that native material equilibrates into the selected branch under that strain, plus proper-volume and area measurements, is still required to use this result in the gravity chain. This assay supplies an exchange gap above the uniform reference. SI rest mass would additionally require physical energy, momentum and vacuum identifications. [Stress and proper-area requirements](GRAVITY_CHAIN.md#one-experiment-joining-strain-work-and-area)

From the RER root, with the adjacent `large-defect-collider` checkout present, run

```sh
node model/candidate_laws/reciprocal_seam/openwave/row_19/level13_collider.mjs --verify
node model/candidate_laws/reciprocal_seam/openwave/row_19/compact_coupling_work.mjs --verify
```

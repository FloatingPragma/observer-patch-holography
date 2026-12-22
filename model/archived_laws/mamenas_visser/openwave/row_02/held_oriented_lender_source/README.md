# A held circular neighbour changes the freshly conditioned gateway readings

The two level-13 contours are the same as in the fresh-contour comparison. The clear archived reference at 185/3 is independently heralded on a locally clocked circular line. The other gateway uses the corresponding archive stock at 1642/0. The neighbouring contact used for each clock comes from the frozen contour. The herald supplies an orientation. The native comparison and each subsequent sign decision run on the resulting material stock. Both stations keep that reference fixed while conjugating only the two gateway probe orbitals. The degenerate gateway retains its full sign tape without claiming a signed phase calibration. [Design and rejection criteria](DESIGN.md) · [Frozen contour and archived materials](../fresh_native_contour/README.md) · [Complete receipt](records.json.gz)

The computed signed component common to the two probes is **+0.027492** and **+0.026683** with the independently oriented neighbours held. The seeded station readings range from +0.027660 to +0.027776 and from +0.026196 to +0.026843, with simultaneous radius below 0.003389. Reversing the neighbour's circular orientation reverses the common signed component. A classical equal mixture of the two orientations and the original raw archived stock each give zero computed common component. Copying the charge address erases both coherent quadratures. Changing the global phase of the reference ray preserves the complete probability and coherence records. [Finite conjugation and response identities](HeldOrientedLenderSource.lean)

The independently measured complex coherence and accepted fraction distinguish the held material from a scalar phase applied only at the terminal cut. Such a phase must preserve both accepted fractions and both fringe magnitudes, and give the same phase shift to the two probes.

- At 185, holding the oriented neighbour changes the cold accepted fraction by about −0.0955 and the upper fraction by +0.1074. The cold and upper phase shifts differ by about 0.138 radians, with combined radius below 0.040438.
- At 1642, the corresponding accepted fractions change by about −0.0148 and +0.1712, with simultaneous radius below 0.001398. The phase-shift disagreement lies inside its counting and calibration bound. The upper fringe magnitude rises by about 0.111 and the acceptance changes alone reject the terminal scalar model.
- The supplied positive and negative scalar controls each give the calibrated common phase shift to both probes within the propagated bounds. Both the fringe and the accepted population agree with the raw baseline within their intervals.

The result shows that a preparation fixed independently of the probe can produce a signed component that survives conjugating the probe. Its simultaneous effect on the accepted population and the fringe identifies a response of the coupled orbital comparison. The terminal scalar rejection concerns a scalar that acts after the contour and leaves its previous branch records unchanged. A field that also changes the source dynamics lies outside that particular comparison.

## Work and refund

The two endpoint spectra are read on separate blank, single and paired lots. The contour work per offered start is about 0.445 and 0.493 with the raw references. The lower circular heralds give about 0.605 and 0.590, while the reversed orientations give about 0.251 and 0.290. These are same-gateway spectral increments above the two cold sector lines. The separate loan and refund conserve the common spectral sum. Unavailable refunds and the remaining orbital excitation are explicitly booked. The disjoint four-lot records include all such trials. The measurement leaves the absolute cold charge floor and the complete physical field-work interpretation open.

**OW-02 scope.** This experiment identifies a supplied oriented preparation that produces a native probe-even response. Opposite phases of an independently calibrated scalar give different records precisely where a scalar should. Neither experiment identifies a spontaneous signed electric field or sets the electron rest-energy anchor. [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L102)

## Replay

From the repository root:

```sh
python -m model.candidate_laws.mamenas_visser.openwave.row_02.held_oriented_lender_source
```

Add `--archive PATH` to verify the sparse archive against the USB. The script uses the native lender, native handed-field and fresh-contour producers. The saved detector banks are simulated draws from those declared preparations and operations. Verification compares against the existing receipt. Run the finite identities from `Lean/`.

```sh
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/held_oriented_lender_source/HeldOrientedLenderSource.lean
```

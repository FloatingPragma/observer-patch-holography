# Boson comparisons on the 10-million-cell archive settings

The archived booking banks fix nine chronological comparison words across
three source rows. We replayed these settings with fresh preparations and
terminal detectors in two simulated laboratories. The archive supplies
settings and addresses. The counts below come from the replay instruments,
with 4,194,304 starts per detector arm. [Archived word enrollment](../lepton_search/candidate_bridges/README.md)
· [Raw detector counts](results.json)

## W⁺, W⁻ and Z

At the first gateway, independently prepare all four pairs of sector
labels. Record the comparison sign and both terminal labels on each
start. With one marked stock, the marked and clear labels exchange in
49.949–50.043% of starts across both orientations and both laboratories.
The matched posted-product comparator never exchanges the labels. Neither
comparator changes the combined label count. With matching input labels
there are no label changes.

These records test the retained SWAP comparator. For orthogonal sharp
sectors, each signed projector gives two orthogonal output assignments
with squared amplitude 1/4 each. The registered turn preserves the
sectors and their weights. This determines the exact 1/2 exchange
probability independent of orbital preparation and shows why even a
well-resolved exchange supplies no independent weak-carrier tag in this
instrument. [Finite mark-count closure](../../../row_04/number_closure/README.md)

A separately supplied current meter resolves the two charged transition
signs with only one resolved entry per W mode. Their signed amplitudes are
0.3048–0.3052. In the same meter the Z neutral-probe amplitude is
0.2324–0.2328 and the photon neutral-probe amplitude is consistent with
zero. Switching off the absorber vertices gives a null Z control.
Reversing the hypercharge of the reference absorber gives a photon
neutral-probe amplitude near 0.156 at the unchanged field pole. The
simultaneous quadrature error bound is 0.000946 in these meter controls.
The charged and neutral current dictionaries imply those distinctions on
the supplied couplings. Their native weak matter and vertex premises
remain open on the archive paths. [Current instrument and finite dictionary references](../../../../../../experiments/mamenas_visser_family_measurements/particle_properties/bosons/README.md)

## Scalar and Higgs

Prepare the normalized trace pairing of two clear triplets. Give both
arms the same real clear-sector turn word, using the turns of the all-minus
branch as a diagnostic. The trace detector accepts all trials. Comparing
the trace to an unturned reference gives zero phase advance on every
prefix. A supplied 0.4-radian phase on the reference comparison is
resolved. A relative phase plate on just one triplet lowers the final
trace acceptance to about 11.1%.

For every real orthogonal (R), the trace pairing is fixed by (R\otimes R)
because it represents (R I R^\mathsf{T}=I). This explains the exact
stationarity in the measured word family. It establishes a scalar
reference on this shared-rotation instrument. A native connected scalar
response at separated receivers, a nonzero rest gap and independently
measured couplings to the vector or matter modes are still needed for the
Higgs identification. [Prepared scalar dispersion and native null test](../../../../../../experiments/mamenas_visser_family_measurements/scalar_boson/mass/README.md)

## Photon and colour

In an isolated clear-triplet rotor, the first gateway gives two distinct
clock gaps, about (0.542, 1.083) or (0.675, 1.350) radians per isolated
word. Composing seven turns on the all-minus branch gives two distinct
unwrapped clock gaps on every tested word. Using the last port normal as
the local geometric analyzer, the lowest summed longitudinal probability
over the two rotor lines is 0.559 in the samples. The individual probability
bound is 0.001307 at simultaneous 99% confidence. The two supplied exact
transverse references both give zero longitudinal counts, and the axial
reference always clicks. The geometric analyzer supplies no measured
momentum. These rotating triplet lines fail the shared-gap, transverse
pair test on this instrument. [Native emission and separate longitudinal receiver](../../../row_29/emitted_plane/README.md)

On the shared clear triplet word, a prepared symmetric-traceless colour
reference never reaches the antisymmetric colour receiver. The matched
internal colour pulse puts all starts in that receiver. Conjugation by a
shared real orthogonal matrix preserves symmetry, antisymmetry and trace.
This establishes the obstruction for every such shared word and isolates
the colour-mixing premise that needs a native interaction.
[Colour pulse and receiver construction](../../../../../../experiments/mamenas_visser_family_measurements/gauge_bosons/mass/colour_witness.py)

## Reproduce

From the repository root run the following with the deposited bridge
receipt available. The comparison reads no AWS data beyond that receipt.

```sh
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search
```

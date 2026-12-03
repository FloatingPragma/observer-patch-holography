# Can a remote observer read the sign of a source’s electric pulse?

On six indexed birth fixtures, a receiving port two cell gateways from the source distinguished positively charged colour probes from a negatively charged weak probe. This result required preparing four source species in equal proportions and applying one common calibrated electric pulse. A weak birth used by itself produced colour and weak contrasts with the same sign. These two measurements distinguish a transported charge-dependent response from an identification of the source with an emitted photon. [Simulated detector counts](collider-field.json) · [Executable](collider_field.py)

## What the receiving observer compares

The chambers use the two Level 13 and four Level 202 indexed source–partner gateways. A homogeneous weak-upper background fills the material ports. On separate replicas, the emitter substitutes a single species across the two emitting mouths in the coherent word $(|a\rangle-e^{-iq_k\theta}|b\rangle)/\sqrt{2}$. The pulse changes the relative phase at one mouth. The four charges in this calibration are $(1/3,1/3,1/3,-1)$ and the weak upper has charge zero. The pulse and equal proportions are instrument settings. Each shot conserves its stock number and total charge, and the receiving analyzer has no access to the choice of source species. [Material propagator](../row_26/level13_material_probe.py) · [Electric comparison on the native code](../../experiments/neutral_current/q_projection.py)

The material evolves with $H=\sum_e(I-S_e)/2$. The load-contrast term is zero in this equally loaded chamber. The receiver compares two local Ramsey arms, one using its species probe and one using its reference. The real and imaginary parts of the return amplitude give two independent click probabilities $(1+\Re z)/2$ and $(1+\Im z)/2$. A suite of fresh replicas compares both pulse signs, five probes, two pulse amplitudes and seven exchange exposures. Receiver positions were chosen by graph distance before the measurements. Counts are simulated binomial draws. The unit of exposure belongs to the commissioned exchange generator.

For source species $k$, let $z_s$ be the matching-species return and $B$ the unperturbed one-body return at the receiver. A distinct species gives $(z_s+B)/2$. To derive this, split the two distinguishable stocks into a symmetric part, propagated by the two-stock exchange, and an antisymmetric part, propagated by the exterior square of the one-stock exchange. Contract the latter with the freely evolved input word. Orthogonality of the initial emitter and detector leaves exactly $B$. An independent ordered two-label generator verifies this readout on a Level 13 aperture.

A weak-only source gives half the matching-species *complex-amplitude* contrast on every colour probe, with the same sign. For an equal mixture, the term common to all probes has zero linear variation because the four source charges sum to zero. The remaining species-specific term is proportional to $q_j$. All four probes have the same unpulsed return, so their phase slopes also carry these proportions whenever that return is nonzero. The neutral-upper linear variation vanishes. The same construction transports an imposed traceless colour axis when the emitter uses that pulse instead.

## A named comparison

At Level 13 source 1,002,002 and receiver 1,002,000 port 10, the nearest source mouth was six material-port edges and two cell gateways away. With 12 exchange exposures, the three fitted colour phase slopes were each $+0.00062201$. The lower weak and upper weak slopes were $-0.00186603$ and zero. At pulse angles $\pm0.60$, one colour probe’s imaginary-quadrature counts were 727,964,650 and 727,575,359. The lower weak counts were 727,239,812 and 728,240,624. Each count used $2^{30}$ simulated shots. The finite-angle readings contain higher-order effects. The exact proportionality refers to the derivative at zero.

All six fixtures resolved the opposite signs on all three colour probes at distance two after 12 and 16 exposures. The simultaneous 99% error bound for every signed click-fraction difference is 0.000117 across 10,920 comparisons. Neither of the two radius-three controls resolved all three opposite signs at distance three. Source and detector interference contrast also changes in magnitude. Establishing a free electromagnetic quantum would require identifying the released mode on an independently specified physical reference, with transverse response and dispersion on the same observer clocks. [Carrier removal and direction-reversal experiments](../../observer_tests/photon/CARRIER_SIDEBANDS.md)

Run from the RER root with the sibling collider checkout and SciPy.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.collider_field --verify
```

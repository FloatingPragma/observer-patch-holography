# Which tag arrives at the far station?

Across two Level 13 and four Level 202 registered birth geometries, a receiving station caught **17,372,669 neutral weak stocks** in the undriven comparisons. Every arrival gave the upper weak component. A positive control using the registered signed port turn at the source gave **808,574 lower-component detections** from upper preparations. The receiver also caught **52,110,496 colour stocks** on idle runs and recovered their prepared colours in every case. These counts are seeded multinomial draws for repeat preparations of the finite collider. The archived births provide the source addresses, three mouths, partner and wiring. The preparations and receiver assay belong to this experiment. [Executable](flavour_transport.py) · [Detector counts and complete measurements](flavour-transport.json) · [Archived weak pair measurements](../openwave/row_09/README.md)

## Internal labels

Place one stock in a vacant collar and let the declared exchange and squared-load contrast act. Write $D$ for the degree matrix and $A$ for the material-port adjacency. For a stock with any one of the five labels, each neighbouring vacancy contributes 8 units of contrast and the exchange moves the entire stock. The one-stock generator is

$$H = [8D+(D-A)/2] ⊗ I_5.$$

At the receiving station the probability for label $b$, given emitted label $a$, is the arrival probability multiplied by the squared internal overlap $|⟨b|a⟩|^2$. It remains true for a coherent superposition of launch sites. Colour readers distinguish the three individually prepared basis labels. On the 120-port collars all five labels have exactly the same exchange spectrum with extreme lines 40.154242 and 51.691877. On this one-stock code the sole neutral label is the upper weak component. These identities preclude an internally generated generation oscillation or colour-dependent mass splitting on this construction. An excitation made from several stocks or defects can have additional accessible degrees of freedom. [Charged and neutral assignments](../openwave/row_01/README.md) · [Seam energy construction](../openwave/row_19/LEVEL13_PAIR_ENERGY.md)

## Can three mouths supply three neutral channels?

The observer can prepare the same upper stock at any of its three mouths. Its partner compares stock arrivals at its own three mouths, using matching apertures and any of seven predetermined exposures. A stringent source setting is an equal superposition with opposite signs at the two mouths away from the booked shared seam. This tests the receiver's sensitivity to path information which is lost if the readings are reduced to a single hop count.

| Ports in open collider collar | What the partner records for that source |
|---|---|
| 48 and 120 | Exactly zero amplitude at each of the three receiving mouths at every exposure. |
| 228 | The first nonzero integer moment arrives at order 13. At exposures 64 and 512 the probabilities to catch the upper stock are 0.00199445 and 0.18347904. At 512 the six partners caught 1,152,693 upper stocks on 6,291,456 fresh preparations. |

The all-exposure result at the smaller collars follows by Cayley–Hamilton. For the integer generator $2H=17D-A$ and the signed two-mouth preparation $v$, all three measured entries of $(2H)^jv$ are exactly zero for every integer $j$ from 0 through $N-1$, where $N$ is the collar size. The executable checks these moments with integer arithmetic. At 228 ports the first nonzero entries are a permutation of (16,-16,0) at order 13. At exposure 512 the three singular values of the projected source-to-partner map are 0.42834, 0.42078 and 0.06145. The larger collar therefore supports three distinguishable spatial channels between these stations. Their transmission probabilities differ, and every caught stock retains the same internal weak tag. Identifying three neutrino flavours would require reproducible generation-selective production and detection in independent observer records. The exposure unit here is the collider's exchange parameter. [Per-station path matrices, moments and registered controls](flavour-transport.json)

Run from the RER root with the sibling Large Defect Collider checkout available.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.flavour_transport --verify
~~~

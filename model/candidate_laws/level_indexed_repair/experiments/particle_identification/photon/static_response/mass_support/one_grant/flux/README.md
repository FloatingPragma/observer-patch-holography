# Can magnetic link phases explain the asymmetric single-grant arrivals?

**Observer 32670726 set the same two gates for a flight and its reverse. Of the 56 grants caught in each direction by the late gate, 21 had arrived by the early gate in one direction and 55 in the other.** The two fractions, **3/8 and 55/56**, differ by **17/28**. Static link phases alone in a bipartite coherent hopping model cannot give this asymmetry under a common elapsed-time calibration.

### 2a, 2b · Pay for the reading at both gates

Run the [earlier single-grant preparation](../README.md) at ring positions 2 and 3. Observer 32670726 receives a first motor payment from 32670723, authorizing launch. Before each subsequent motor turn allow one science payment if the grant is still travelling. At the clock's third motor receipt, query the destination on a copy of the bank. If the destination cannot issue, add one grant, then witness the payment. Repeat the query from the continuing science bank at motor receipt 16, after every science unit has stopped. The holds, queries and service permissions are supplied. The first three entries on the clock are motor receipts alone in every arm.

| Launch position and destination ring position | Destination catcher | Pays without a grant at motor receipt 3 | Pays without a grant at motor receipt 16 |
|---|---:|---:|---:|
| 33363969 → 33360896 | 33360903 | 21/320 | 56/320 |
| 33360896 → 33363969 | 33363974 | 55/320 | 56/320 |

The opposite launches use the same 320 recurring door configurations with equal weight. In the control trials a blank needs one grant for the queried job. Directly funding the catcher makes it immediately payable. The [reader](read.py) checks both ends of every payment through each cut, matches every science passage to the earlier complete books, and decodes each separate funded assay. Complete Level 1 and two Level 202 collars reproduce the readings. A common error allowance on the four raw totals must reach 476/47 counts for their ratio intervals to meet. These are complete finite counts over the enrolled settings.

### Which phase dynamics would predict reciprocal readings?

Consider a single coherent excitation with stationary generator $H_{\rm eff}=E I+A-iK/2$. The Hermitian matrix $A$ couples only opposite sublattices. Its hopping magnitudes and link phases are arbitrary, including a nonzero phase around the hexagon. The real on-site energy $E$ is common. $K$ is diagonal nonnegative absorption. For the diagonal matrix $\Gamma$ that alternates $+1,-1$ around the ring, put $H=H_{\rm eff}-EI$. Then $\Gamma H^\dagger\Gamma=-H$. Exponentiating gives $\Gamma U(t)^\dagger\Gamma=U(t)$ after removing the common phase, hence

$$
|U_{ji}(t)|^2=|U_{ij}(t)|^2 .
$$

This identity holds at every elapsed time and survives any rephasing of the six site basis vectors. If an enrolled detector counts local absorption, its cumulative signal for a localized input at $i$ is proportional to $K_{jj}\int_0^T|U_{ji}(t)|^2\,dt$. Normalizing the early count by the late count cancels positive fixed source and catcher gains, including the absorption prefactor. The reciprocal experiment must give the same fraction. A common distribution of elapsed times at each gate preserves the equality. One may also mix such generators if the two directions retain the same mixture after their fixed gains are removed.

The observed fraction violates this prediction on the measured gates. Interpreting those gates as common physical propagation-time windows is a further premise. Different real on-site energies, extra couplings, or direction-dependent acceptance or timing can fall outside this test. Changing the ready door at each paid visit already accounts for all the observed paths on the ordinary law. The finite path theorem permits a phase around a loop when a physical connection and its character have been established. Those quantities require an independent calibration on the travelling preparation. [Finite path theorem](../../../../../../../../../../Lean/Screen/HolonomyInterference.lean) · [Charge and interference measurements needed on a travelling excitation](../../../../../charge/flux_phase/README.md)

Run `python3 -IBS read.py` for the archive-only check. Run `python -IB acquire.py` in the project environment for the native acquisitions. [Preparation and predictions](PLAN.md) · [Level 202 books](level202.json.gz) · [Level 1 books](level1.json.gz)

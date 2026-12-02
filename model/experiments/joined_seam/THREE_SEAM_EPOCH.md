# Repair agreement on a three-seam path

With flight parked, two observers can swap the service order of the two outer seams on a four-port path when both services stay on the same side of the gateway's slot. The complete instruments agree under comparison by physical seam address. All six service orders agree on the span of 2,375 of the 2,401 material basis columns. There is also a same-source obstruction. On a sharp alternating load, prioritizing the gateway over both outer seams changes their accepted records with probability one. [Exact calculation](three_seam_epoch.py) · [Record receipt](three_seam_epoch_records.json)

## Address-keyed agreement

Use the induced path $(0,1,82,83)$ in federation level 0. The outer seams $A=(0,1)$ and $B=(82,83)$ are internal to different cells. Their connecting seam $G=(1,82)$ is a federation gateway. Park the other contacts, start all three collars blank, and deliver one request for each seam before the epoch. Use three service slots of length $\pi$ and synchronized running hands. Each slot freshly reads absolute load contrast by the local write and unwrite. At contrast two it commits the native charged write. Otherwise the quiet operation is the identity on the stock. The complete public flags are commit or quiet at each of the three addresses. The private sign and coin remain coherent in each committed collar.

The address-keyed instrument includes those three flags, the terminal material, the full written collars and the terminal hand read. The chronological tape retains the starting request arrivals and the time, address and result of each service. Different service orders give different chronological tapes. A reader comparing time-stamped service provenance can distinguish even the two orders of disjoint services. The agreement here is for instruments compared by physical address, including the terminal clock at the common exposure $3\pi$.

The setting gives a direct argument for the exact condition on a sharp load. Each successful write replaces a double and a vacancy with two load-one ports carrying the weak determinant. It removes every ready seam incident to either port and creates no ready seam. Consequently the accepted addresses form the matching obtained by greedily selecting from the *initially ready* seams in the service order. Every quiet leaf contributes its identity with its address flag. If two orders select the same matching, their writes act on disjoint tensor factors and commute, including their signed collar amplitudes. If their matchings differ, an observer distinguishes the orders by querying the differing accepted address with certainty. Pairwise disjoint initial ready seams therefore give agreement for every order. If two initially ready seams share a port, either one can be put first, yielding different accepted addresses.

The replay applies the actual seven-level charged write on all $7^4=2,401$ material basis columns in every order. It verifies exact normalization and orthogonal supports, load and charge conservation, and descent of $\sum_v n_v^2$ by two for each commit. Every terminal column has absolute contrast at most one on all three requested seams. A repeat leaves the accepted collars closed and finds the blank ones quiet. The hand lift preserves the clock factor because all three slots start from synchronized hands and the common on-site running commutes with the writes and detector effects. [Running hand](RUNNING_CLOCK.md)

The four classes of equal address-keyed instruments over the entire local material domain are $\{AGB\}$, $\{ABG,BAG\}$, $\{GAB,GBA\}$ and $\{BGA\}$, where the leftmost service runs first. For the 71 of 81 sharp occupation patterns with pairwise disjoint ready seams, the signed branch columns agree in every order. By linearity they agree on the span of the associated 2,375 material columns, including an arbitrary untouched reference. Any common downstream instrument on that interface gives equal record laws there. This is a scoped same-source repair instance. The premise allowing every order on the whole local domain has the counterexample below. [Protected normal-form theorem](../../../Lean/ObservableNormalForms/ObservableNormalForms/ObserverConfluence.lean)

## Two written-collar phase reads

Prepare one double on each outer seam. A native half contact on each blank outer seam supplies independent phases $\pm i$ between its two possible double locations. In either outer-first order both seams commit and $G$ is quiet on every component of this preparation. Observers read the two terminal signed collar quadratures while summing over the coins and material stocks. For each of the four phase pairs, the corresponding pair of signs is recovered with probability one. The equal branch maps thus include a joint phase read on two simultaneous retained records after the two writes. [Single-collar phase reference](SAME_SOURCE_EPOCH.md#read-the-phase-and-current-after-handoff)

## Write-order obstruction

Prepare the same sharp stock $(2,0,2,0)$ in both arms. Observers compare the accepted seam flags and terminal occupations after three slots at the same exposure.

| Service order | Flags on $(A,G,B)$ | Terminal load | Descent in $\sum_v n_v^2$ |
| --- | --- | --- | --- |
| $ABG$ | Commit, quiet, commit | $(1,1,1,1)$ | 4 |
| $GAB$ | Quiet, commit, quiet | $(2,1,1,0)$ | 2 |

Both endpoints pass the three live absolute-contrast tests and conserve the same load and charge. The protected address readings differ at total variation distance one. The reversed alternating stock $(0,2,0,2)$ gives the same flag discrepancy. Sharp doubles at port 1 alone and port 82 alone distinguish which outer edge was served before $G$ and distinguish all four order classes together. The only operations whose order changes in these controls are the repair services. The earlier two-seam flight control changed the position of flight relative to a commit and retained the same terminal stock. [Earlier flight-order control](SAME_SOURCE_EPOCH.md#same-flights-and-final-stock-different-protected-record)

The result restricts which service reorderings can stand for one shared observer fact on this declared interface. Network-wide read-set locality, a scheduler's fairness, a transaction publication rule and agreement with flight inside the epoch remain separate theorem premises.

From the RER root, replay the exact result and the chronological tapes for the sharp controls.

    python3 -B -m model.experiments.joined_seam.three_seam_epoch --check

Use `--tapes` to regenerate the chronological service logs and the exact terminal branch coefficients for every source column and service order. The receipt checksums cover those full tape sets.

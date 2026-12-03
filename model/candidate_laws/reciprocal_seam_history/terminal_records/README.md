# What the two v1 terminal observers can distinguish

The [Reciprocal Seam v1 specification](../replay/V1_SPEC.md) writes a signed record when a double and a vacancy meet on a blank work seam. It gives the two single stocks an antisymmetric weak state. Three booked exchanges then carry both stocks to their detectors. At cut 14 the apparatus measures both ends along the same Cartesian axis on three separate preparations. The formation counts, classical instruction model and detector bound below apply to this menu. [V1 inputs and rejection rules](PROTOCOL.md)

Coupled v2 has a three-cut acquisition. Its chart and signed port exposures can rotate a weak stock. The endpoint readers sample Cartesian spin settings on separate random streams and retain both outcome bits. Its 24 additional analyzers read the five-level code against a held reference. A Bell comparison on v2 would need the effective spin directions and corresponding joint returns for a common enrollment under its own operations. [Coupled specification](../../reciprocal_seam/SPEC.md) · [Coupled bookings](../../reciprocal_seam/coupled/coupled_run.cpp) · [Detector tables](../../reciprocal_seam/coupled/make_tables.py)

## What survives in the records

We enrolled strict repeat events from the local completion receipts before opening the terminal results. In the complete 320-owner pilot there were 480 repeat appointments: 467 quiet, five strict and eight refused. All five strict pairs arrived with unit loads at all three transfers. Each pair gave opposite signs in every matched cohort. The deposit specifies the same measurement frame for the two ends. A receiving observer's acknowledgment of a pre-choice trial herald would require another service.

The first shards of the retired v1 level-13 and level-202 releases support a separate historical comparison. Use every lower forming owner with ordinal in [65536, 131072). Membership depends on the strict receipt. Coverage determines whether both paths can be read. Each traceable pair finished outside its two forming cells, with nonadjacent detector owners.

| Published shard | Strict repeats | Traceable | Outside shard coverage | Opposite on X, Y, Z | Opposite after reassignment on X, Y, Z |
|---|---:|---:|---:|---|---|
| Level 13 sphere | 1,438 | 1,424 | 14 | 1,424 on each axis | 728, 738, 748 |
| Level 202 slice | 1,444 | 1,420 | 24 | 1,420 on each axis | 738, 728, 722 |

These are simulated detector readings. The lower-end window contains 98,688 bookings on the sphere and 98,423 on the slice. Of the 38 censored formations, 14 lack the partner's formation record in the shard and 24 lack complete flight coverage. All remain in the enrollment count. A source that gives the partners complementary three-bit records and answers each terminal question with its local bit reproduces the matched observations, including the loss of correlation after shuffling the partners. The [released C++ kernel](../replay/joined_run.cpp) uses that representation to sample the restricted menu. Its granting and routing rules ignore the private spin bits. A quiet or refused appointment preserves them, and a flight exchanges the complete stocks. Induction therefore propagates the equivalence through all those bookings. A native contact probe checks both material orders, quiet and refused branches, flight and the cut-14 bytes. [Source probe and finite local search](local_extension.py) · [Enrollment and observer routes](../replay/pair_enrollment.py)

Even adding all six *crossed Cartesian* questions would leave a local explanation. For ideal fair signs the nine pair laws fix all three first moments and all three distinct second moments of the local signs. For bits written as signs the full family is $p(s)=(1+t\,s_Xs_Ys_Z)/8$, with $-1\leq t\leq 1$. The endpoints use only four distinct instructions each. Only single-axis pairs enter that comparison. Storing three separate simulation copies in one byte also fixes a coupling between copies, which is not an additional joint spin measurement.

## Which change to the apparatus decides the question?

On a trusted two-qubit bench let $e_i$ denote the probability of equal signs on axis $i$. The singlet projector is $(I-X\otimes X-Y\otimes Y-Z\otimes Z)/4$. Its probability is $1-(e_X+e_Y+e_Z)/2$ on **any** two-qubit state. Thus perfect matched anti-correlation fixes the singlet once those local operators and the common input ensemble are independently justified. The instruction source shows why the archive alone cannot establish that operator identification.

As competing strict-write laws, retain the two signed material orders and apply I, X, Y or Z to one weak stock after formation, with arbitrary probabilities. All receipts, loads and routes have the same laws. The three equal-axis error probabilities recover all four mixture weights: the singlet weight above and the three cyclic permutations of $(e_Y+e_Z-e_X)/2$. This identifies the full Pauli-mixture family on the trusted bench. It identifies only the Bell-basis populations for a general two-qubit state. The identity operation implements the singlet supplied by the specification. Equal mixing over all four operations is a rotation-invariant competing source with the same material bookings.

Choose Z or X at the left detector and the negative normalized sum or difference of Z and X at the right. Form the Clauser–Horne–Shimony–Holt score $S=E_{00}+E_{01}+E_{10}-E_{11}$ from the four joint sign tables. The eigenstate Born reader on the transported singlet gives $2\sqrt2$. Every setting-independent distribution of local instructions with independently chosen analyzer settings gives $|S|\leq2$, including arbitrary private randomness. One can optimize every right-hand truth table on the existing local three-bit register. The smallest possible worst-setting total variation distance from the singlet tables is $(\sqrt2-1)/4=0.103553$. A local reader attains that distance; the inequality follows because changing a joint law by distance $d$ changes its correlation by at most $2d$.

**One added analyzer direction suffices.** Keep Z and X on the left. On the right keep negative Z, which relabels the existing Z outcomes, and add $-(Z-X)/\sqrt2$. The singlet gives $S=1+\sqrt2$. To optimize over every use of one extra common direction $n$, label the four settings by signed Cartesian axes or signed $n$. Every singlet score reduces to $k+v\cdot n$, since $n\cdot n=1$. Maximizing over the unit sphere gives $k+\lVert v\rVert$; enumerating all 4,096 signed assignments gives the same optimum. The Cartesian instruction law supplies the lower bound on the number of added directions needed.

Independent symmetric detector loss at efficiency $\eta$ gives $S_{\rm all}=\eta^2 S+2(1-\eta)^2$ for these unbiased pairs when each missing outcome is scored plus. The formula includes both single misses and double misses. The two-bisector test requires $\eta>2/(1+\sqrt2)$, about 82.84%. With just one added direction it requires $\eta>4/(3+\sqrt2)$, about 90.62%. These are predictions for ideal independent erasures on pre-enrolled trials. The 38 archive coverage failures are a different selection mechanism. [Density matrices, detector bins and analyzer search](detectors.py)

### Can the registered receiver build that direction?

Follow one unknown weak stock through the published operations. The contrast guard cannot consume a load-one stock, a transfer permutes whole stocks, and the terminal analyzer reads one Cartesian sign on that preparation. Independent helpers and classical choices can randomize this read. Every binary click effect lies in the convex hull of $0,I,(I\pm X)/2,(I\pm Y)/2,(I\pm Z)/2$. The eight vertices respectively discard, accept, or read one sign. Averaging over a classical decision tree gives mixtures of these effects. Arbitrary external classical randomization realizes the full hull. This is a statement about one incident stock with no coherent interaction between it and a prepared helper.

For the bisector $n=(Z-X)/\sqrt2$ the sharp click effect is $(I+n)/2$. Every vertex $E$ satisfies $\operatorname{tr}(nE)\leq 1/\sqrt2$. The difference of click probabilities on the two eigenstates of $n$ therefore falls short of the desired unit contrast by at least $1-1/\sqrt2$. One of these inputs has error at least $(1-1/\sqrt2)/2$. One fair bit selects the positive Z or negative X click with equal probability. Its error is at most that bound on every input, with equality on the two bisector eigenstates. The smallest possible worst-input error is **14.64 percentage points**.

A concrete modification uses the same Z detector. In the common spin frame let $Q=(I-iY)/\sqrt2$ carry the Z axis to X, and supply $U=(I+Q)/\sqrt{2+\sqrt2}$ on the addressed weak stock. The local executable verifies $U^2=Q$. Applying $U$ or its inverse before the Z read produces both bisectors, with a sign relabeling. The registered flight and formation need no modification for this comparison. The additional coherent operation is an apparatus choice. An independent build must demonstrate that rotation on separately prepared probe stocks before using a tilted return to identify the source.

## Laboratory comparison

Hensen and colleagues tested electron spins at stations 1.3 km apart using an event-ready herald, independent setting choices and a fixed outcome rule. Of the 4,746 saved two-photon candidates, 1,028 had both photons inside their channel-specific timing windows. Opposite channels gave 361 central heralds. Of those, 358 passed the excitation veto, 248 passed the invalid-marker veto and 245 passed both. All 245 entered the spin-outcome table, including dark and late binary readings. The four settings had 53, 79, 62 and 51 trials, yielding 196 wins and $S=2.42250$. The authors' input-bias allowance gives a local-null upper tail of 0.03917, allowing memory between trials. This tests a local instruction model of the laboratory experiment under its locality and setting assumptions. The Reciprocal Seam archive lacks the independent rotated choices and spacelike timing calibration needed for that comparison. [Experiment](https://doi.org/10.1038/nature15759) · [Authors' data](https://doi.org/10.4121/uuid:6e19e9b2-4a2d-40b5-8dd3-a660bf3c0a31)

A perfect independent singlet on the ideal two-bisector bench wins each trial with probability $(1+1/\sqrt2)/2$. Its probability of at most 196 wins in 245 trials is 0.01375. This retrospective comparison tests the assumption of an ideal lossless source and ideal spin readout on every herald. The experiment has preparation and readout imperfections. Its binary fluorescence reader assigns a dark result one of the two signs. Those observations cannot separately identify the three-outcome model's erasure efficiency. Selecting an imperfection to fit this count would use the comparison as calibration. [Offline event recount](delft.py)

## Reproduce

Run these commands from the repository root. The pilot and native contact probe use a POSIX C++17 compiler. The local search and quantum detector tables need no downloaded data.

```sh
python -OB -m model.candidate_laws.reciprocal_seam_history.replay.pair_enrollment
python -OB -m model.candidate_laws.reciprocal_seam_history.terminal_records.local_extension
python -OB -m model.candidate_laws.reciprocal_seam_history.terminal_records.local_extension --native
python -OB -m model.candidate_laws.reciprocal_seam_history.terminal_records.detectors --pilot
python -OB -m model.candidate_laws.reciprocal_seam_history.terminal_records.detectors
python -OB -m model.candidate_laws.reciprocal_seam_history.terminal_records.delft /path/to/data.zip
```

The v1 bulk downloads have been retired. With a saved v1 first shard, run `python -OB -m model.candidate_laws.reciprocal_seam_history.replay.shard_pairs level13 /path/to/00000.jlh` or substitute `level202`. The reader verifies the original shard length and digest before reconstructing the pairs. The native pilot above can be replayed from the checkout. [Dataset retirement record](../../../../docs/research/LSS202_DATA.md#retired-reciprocal-seam-v1)

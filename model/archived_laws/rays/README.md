# Rays

**An [archived repair law](../README.md#rays-marked-laps) for marked laps around the vertices of a triangular screen.** Two neighbours compare readings, agree on one word and pass a pattern of twelve signs to the next meeting. This gives a testable probability for a later reading without supplying a Born sampler. The final OPH law remains open. [Unison Spindle](../../candidate_laws/unison_spindle/README.md) remains the executable reference and [Unison Loom](../../candidate_laws/unison_loom/README.md) its control.

[Scorecard](SCORECARD.md) · [Repair](law.py) · [Marked laps](rings.py) · [Calibration](CALIBRATION.md) · [A3 proof](A3.md) · [Effect domain](EFFECTS.md) · [Geometry](geometry/README.md)

## What an observer can predict

Ask the same question twice with a different question in between. Use ports 0, 1, 0 at the three marked contacts around corner 6. On 20 homes observer 9 receives the first and last words together on its first nonempty journal addition. The middle answer arrives on its second. Observer 36 on 80 homes makes the corresponding comparison. With the prescribed independent proposals, **the first and last signs agree with probability 3/5**. Keeping the first sign pattern through both handoffs instead predicts certainty. Each outcome is a classical record.

The same comparison also probes the information available to the observer. In the provisional ensemble used for A3, seeing the two agreeing slots of the final report certifies success of the preceding meeting. Allowing publication to continue past a failed comparison changes the projected endpoint agreement to 1/2. The distinction is visible before the middle word arrives. [Derivation](A3.md) · [Return counts](records/returns.json)

## The repair

1. **Supply the preparation.** Use the oriented screen and its twelve-port frames. At every vertex mark one starting side, choose an initial assignment of opposite signs and prescribe one question per incidence. Each path goes around its vertex once. On refinement the old marks map to the corresponding first half-edges. New corners receive their own programmes.
2. **Make two readings.** At the opening, each author exposes its assigned signed port and measures two columns of thirteen integer counts. After the opening both authors use the incoming answer to the requested question. Translate the columns into the same chart. A blank pair leaves no entry. Matching offers agree immediately.
3. **Resolve a disagreement and pass the next comparison.** At every active contact each author proposes an independent isotropic line. Keep the line with the larger absolute projection on the question axis. If the offers differ, accept that author's word. Write the same word into both slots. Orient the selected line to give the accepted sign at this port. Retain the signs of its projections on all twelve ports. The next meeting uses one answer from this table and replaces the table. The closing meeting ends the path. No identification of the last and first signs is imposed.
4. **Deliver the records.** Each agreed pair has a corner and a position on its path. Two neighbour rounds within that corner distribute the pair locally. After that, neighbours exchange the corner books and forward only fresh entries until no entry remains to send. Repeated copies are idempotent. An inconsistent duplicate is rejected.

The ideal sign transition from a signed question $(a,s)$ to port $b$ is
$$
\Pr(T=t\mid a,s,b)=\frac{1+st\,a\cdot b}{2}.
$$
The port vectors here are calibrated unit directions. The factor follows from selecting between two lines and consuming the winner once. The [implementation](law.py) draws cube proposals, rejects the exterior of the ball and extends the random inputs until interval comparisons decide the signs and winner. It uses indexed pseudorandom streams for replay. The formula concerns ideal independent bits. A finite seed list cannot establish that distribution. Recovering all the effects and instruments of algebraic quantum mechanics is a further problem. The [restricted single-use interface](EFFECTS.md) gives a concrete obstruction.

## Agreement on meaning

**A1.** The [carrier](screen.py) and [actuator](instrument.py) specify the frames, two probe columns, gain and exposure. The continuous response is a calibrated input. At the standard setting the complete word distinguishes 24 signed questions. At zero exposure every question is silent.

**A2.** A change of chart permutes the twelve port coordinates of each column and leaves its thirteenth coordinate fixed. Translating from one chart to another and then to a third cancels the intermediate permutation. Re-express the question, columns and carried table together. The selected sign and decoded word are unchanged. Restriction to common addresses commutes with that translation. [Lean transport argument](lean/Meaning.lean) · [Proper turns](CALIBRATION.md)

On reissue, at an inherited corner the start, question sequence, assignment and indexed draws agree. Induction over the handoffs gives the same translated readings on the old addresses. The union of the four children's corner books, restricted to the old addresses, recovers the parent's corner book. The [replay](run.py) checks the participating authors, both offers, accepted pairs and final books. The same entry can arrive on a different local addition.

**A3.** The [ordered reference](A3.md) counts independent crossings and stops a provisional path at the first disagreement. At each admissible view the provisional probability of every feasible reading is a constant multiple of its realized probability. With positive weights and a separating cover containing a full journal this gives the unique entropy minimum. The reference, admissible views and stopping convention matter. The proof leaves open which physical comparison forces this reference.

## Scope of the releases

Each path has a separate memory. Independent paths may be served in either order. Each handoff follows its predecessor. Publication reads the previous frontier, and union on consistent addresses commutes. Each home accepts a given key at most once. Finite enrollment and connectedness give termination and a common completed book. The runner reverses all independent traversal orders as a control. It also checks silent exposure.

| Homes | Programme | Contacts | Free binary signs | Local prefixes | Prefixes with a gap | A3 minimum in bits |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | [23122631](records/ring20_23122631.json.gz) | 60 | 48 | 120 | 27 | 3,516 |
| 20 | [23122632](records/ring20_23122632.json.gz) | 60 | 56 | 120 | 31 | 3,516 |
| 80 | [23122631](records/ring80_23122631.json.gz) | 240 | 194 | 920 | 105 | 104,706 |
| 80 | [23122632](records/ring80_23122632.json.gz) | 240 | 218 | 920 | 101 | 104,706 |

Free signs count the coordinates left after merging deterministic repeats and antipodes. A gap means that an intermediate position between two received positions is absent in that prefix. The minima use one unit of weight per nonempty prefix of each home. They count overlapping views. Each archive contains the preparation, measured offers, a lossless dictionary of paired words and the ordered additions at every home. Dictionary indices and delivery wave numbers are bookkeeping. Physical elapsed time has yet to be calibrated.

**Geometry.** On 20 homes the tested proper records admit round sky caps with the prescribed contact order. At 80 homes, even limiting the test to 900 transmissions with a uniquely identifiable last sender excludes exact nesting of cumulative records on this calibration. That conclusion allows each cap to choose its own center and radius. It leaves other bearing calibrations, a geometry of individual dependencies and approximate limits open. [Proof, clock control and replay](geometry/README.md). The radial reconstruction, a common 3+1D metric and a calibrated gravitational source remain open.

**Causal order.** The 120 additions of the 20 homes admit exact [curved embeddings in both 2+1D and 3+1D](geometry/CAUSET.md). A flat fit on the fixed bearings depends on whether a transfer must have an identifiable sender. [Explore the comparisons offline](geometry/explorer.html).

**Entropy.** [Counting distinct books](STATIONARITY.md) gives opposite first changes of record entropy and log completion count conditional on the measured alignment total. Establishing physical stationarity requires an independently surveyed boundary and changes at fixed proper volume.

## Reproduce

From the repository root use the dependencies in [requirements.txt](../../../requirements.txt) and keep Python assertions enabled. The last command also requires Lake and the [pinned Lean toolchain](../../../Lean/lean-toolchain).

```sh
python -m model.archived_laws.rays.run
python -m model.archived_laws.rays.run --seed 23122631 --homes 20 --observer 9
python -m model.archived_laws.rays.instrument
python -m model.archived_laws.rays.projection
python -m model.archived_laws.rays.returns
python -m model.archived_laws.rays.geometry.check
python -m model.archived_laws.rays.geometry.causet
python -m model.archived_laws.rays.stationarity
python -m pytest -q model/archived_laws/rays
python -m model.evaluation.scorecard --check
bash model/archived_laws/rays/lean/check.sh
```

The first command regenerates all four records and compares the uncompressed bytes with the archived releases. A different integer seed runs a new preparation and prints its hash without writing an archive. The [return experiment](returns.py) uses a shorter path with the same contact and publication rules. It reports sign triples in contact order. On 20 homes the live, single-line and reuse arms gave 590, 567 and 1,024 endpoint agreements in 1,024 trials respectively. On 80 homes the counts were 42, 37 and 64 out of 64. The first 64 indices on the fine screen repeat those of the coarse screen. The single-line and reuse arms are controls. The [Lean checks](lean/check.sh) cover transport, the conditional information projection and sign identities. The link from the physical preparation to these assumptions uses the written proofs and executable checks above.

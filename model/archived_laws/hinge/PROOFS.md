# Hinge proofs and observer records

[Rule](README.md) · [Scorecard](SCORECARD.md) · [OPH requirements](../../candidate_laws/REQUIREMENTS.md) · [Original two histories and controls](issued/README.md)

**What two observers can check.** Hubs 0 and 1 recover every signed command from their common channel. Each uses its own addition count. A question posted to a helper reaches the second hub through a distinct copy. The two observers can compare the question, sign, preparation and order, even though they finish with different numbers of pages. Packet triplets and signed posts have separate ordinals. Neither supplies elapsed proper time by itself.

## Start with the three premises

* **A1 and A2.** [Meaning, hardware and refinement](MEANING.md) proves the commutation of reading with restriction, chart change, seam transport and matched subdivision. It combines the [packet comparison](REFINEMENT.md), [physical words](issued/README.md), [signed update](meaning.py), [proper turns](../fold/GAUGE.md) and [eight local books](patch_service.py). It specifies which marks and routes must be retained. [Cut.lean](selection/Cut.lean) checks the passive transport square. The [native tests](test_native_patch.py) and [prefix tests](test_patch_service.py) tie the statement to the 20 and 80 cells.
* **A3.** [Complete histories](PROJECTION.md) proves uniqueness of the entropy optimum under two different sets of operational constraints. [Unseen](lean/Unseen.lean) checks the separating balance, [Continuation](lean/Continuation.lean) the fixed expectation when some responses are free, and [Projection](selection/Projection.lean) the weighted entropy gap. The [finite enumeration](records/unseen.json) counts exact mathematical branches. [Order equations](selection/PROOF.md) and [menu entropy](selection/SELECTION.md) give another selection proof and higher-entropy controls. Shared pages alone leave the sign law undetermined.

## Follow the same records

* **1 and 2b · Local service.** [Settlement and packet queues](LOCAL_PROTOCOL.md) and [signed delivery](SERVICE.md) give progress and shared causal order. [Full replay](service_replay.py) compares the actual paired posts. The refined routing test is a separate experiment.
* **2a · Quantum measurements.** [Sharp conditioning](SIGNED_INSTRUMENT.md), [effects](SIGNED_EFFECTS.md) and [two-author correlations](BELL.md) use the supplied integer check. The [algebraic proofs](lean/HingeOPHBridge.lean) include the repeat rate, sharp idempotence, diagonal Bell bound, normalized wave power and lane parity. The imported Born, gauge and tensor implications retain their explicit hypotheses. An operational effect quotient, global matter representation and calibrated gravitational probes still need evidence.
* **1 and 2a · Free packets.** [Recovering the opening](PANELS.md), [repair counts](REVERSALS.md), [coherent responses](WAVE_READOUT.md), [phase readings](PHASE_READOUT.md), [three regions](THREE_REGIONS.md) and [retention](RETENTION.md) state which later readings the observers can predict. A persistent local wave is compatible with trapping.
* **2a and 2b · Gravity.** [Local balance](BALANCE.md), [constrained entropy](ENTROPY_SECTOR.md), [regional derivative](lean/Regional.lean) and [tangent](lean/HingeTangent.lean) specify the measured quantities. [Causal order, curved charts and small balls](geometry/README.md) collects the exact order tests, field forecasts and four geometry certificates. [Ranges](RANGES.md) identifies a clock comparison. The chart is compatible with the records. The source calibration, common proper volume and gravitational dynamics remain open.

## From two early readings to a conditional gravitational prediction

On each [six-release preparation](ENTROPY_SECTOR.md) take the count launch as ordinal zero. Each end of side 0–1 subtracts its own count from its first incoming word on that side divided by three. Add their squared differences to get J. The normalized returns are $s q_1$ and $-s q_0$, so the cross terms cancel and $J=2(q_0^2+q_1^2)$. With $X=q_0-3$ and $a=q_1-3$,

$$J-16X-14a=34+2(X-1)^2=E-174.$$

At fixed mean link bits, the change of J equals the change of the power E reconstructed from the late means. The [test](test_transfer.py) runs all twelve releases and checks the two independent changes of preparation. The responses of J and E are both 4 on the first direction and zero on the second. The exterior bit count responds by −4 and zero respectively. Reversing just one end spoils the first match.

[Transfer.lean](lean/Transfer.lean) checks that the change of the count entropy is $\ln(2)\,\delta E$ and cancels the exterior term. Its single-observer bound still needs independent identifications of the source and fixed-volume area with measured errors. Its single-frame tensor bound additionally needs both tensors to be multiples of the same null square. These preparations have no measured proper volume. They are separate from the signed trials.

## Reproduce

From the repository root, use the Python environment described in the [archive guide](issued/README.md). Keep assertions enabled.

~~~sh
python -m pytest -q model/archived_laws/hinge model/evaluation
python -m model.candidate_laws.hinge.native_patch
python -m model.candidate_laws.hinge.unseen
python -m model.candidate_laws.hinge.selection.certificate
python -m model.candidate_laws.hinge.issued.verify
python -m model.candidate_laws.hinge.service_replay
~~~

The [geometry guide](geometry/README.md#repeat-the-checks) gives the replay and Lean commands for its certificates. With [the Lean library](../../../Lean/README.md) built, check the remaining proofs from its project directory.

~~~sh
cd Lean
lake env python3 ../model/archived_laws/hinge/selection/check_lean.py
for proof in Regional Tangent Unseen Continuation HingeOPHBridge Transfer
do
    lake env lean "../model/archived_laws/hinge/lean/${proof}.lean" || exit 1
done
~~~

The Lean files check the stated mathematical implications. The identification of their hypotheses with the installed service uses the finite arguments, executable checks and records above.

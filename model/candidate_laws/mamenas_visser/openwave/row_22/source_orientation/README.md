# Source orientation at a fixed receiver

Two simulated stations read opposite phase signs on equal-spectrum material that had actually crossed a gateway. Both work-writing pins gave a negative quadrature in the fixed Cartesian 0–2 setting. An internal half-turn applied after the odd-link write reversed the sign while preserving the spectrum and Cartesian populations. On eight previously acquired level-13 source–receiver pairs from My Passport, four archived arrivals gave positive signs and four gave negative signs with the same standards and detector. Both gateway signs agreed in each case. [Design](DESIGN.md) · [Complete detector counts](records.json.gz)

| Material in the 0–2 setting | Simultaneous count envelope or resolved result |
| --- | --- |
| Original pin, both exits | Y from −0.07442 to −0.03876 |
| Same pin after a supplied internal half-turn | Y from +0.04110 to +0.07307 |
| Matched-posting vacancy | Y from −0.02002 to +0.01501 |
| Eight level-13 formations, both resolved gateway signs | Four positive and four negative; every purity lower bound above 0.99191 |

The table pools bounds over both stations and the stated cases. The half-turn is a supplied control on the writer pin. The archive signs come from the unmodified preparations. These are seeded draws from the finite detector laws. Each single-copy setting keeps 4,194,304 original starts, every gateway refusal, both signs, the output sector readings and all three terminal bins. On the writer every arriving count retains the original coded-odd work outcome. The archive replay checks the original byte ranges and both sweeps against the earlier accession. [Gateway evidence and USB provenance](../transported_phase/README.md) · [Independent count decoder](verify.py)

## Finite inference

Take the arriving stock as A. At the terminal receiver supply separate fixed standards B and C, and record the three eigenvalue outcomes of the cyclic permutation of the three triplets. Assign the outcomes the three cubic roots of unity. Their mean in the chosen order is $z=\operatorname{tr}(ACB)$. This follows by expanding the trace in a triplet basis and holds for mixed stocks by linearity. With B the axis-$i$ projector and C the plus circular projector in plane $i,j$, this gives $z=(A_{ii}+\mathrm{i}A_{ij})/2$. The two standards and the permutation analyzer are supplied. [Earlier controlled cyclic analyzer](../../row_07/native_loop/README.md)

In disjoint banks the stations read $A_{ii}$ with the Cartesian detector and $2\operatorname{Re}A_{ij}$ from the difference of the two linear polarization counts. The corresponding circular counts resolve $-2\operatorname{Im}A_{ij}$. Inserting these three independent readings into the finite identity predicts both held quadrature means in every plane and gateway sign within the simultaneous uncertainties. Conjugating C reverses the imaginary mean on the real arrivals. The all-real references give zero, and the largest absolute Y allowed by those counts is 0.01916. This calibrates the cycle as a source-coherence measurement on the transported material. [Independent prediction and bounds](verify.py)

The registered preparations and turns in this experiment are real in the Cartesian frame. Thus $X=A_{ii}/2$ for either circular reference. Positivity gives $|A_{ij}|^2\leq A_{ii}A_{jj}$, so a nonzero fringe has $X>0$. Its mean phase cannot have either nontrivial cubic orientation, even though individual detector outcomes include both nontrivial cubic roots. Applying the finite cyclic-holonomy theorem to establish a colour phase needs an independently established closed-route transport in the cyclic-sector image on this same source. That premise remains open. The positive odd-link work result retains its own scope. [Finite cyclic-holonomy theorem](../../../../../../Lean/Screen/HolonomyInterference.lean) · [Odd-link work](../transported_fusion/README.md)

## Replay

From the RER root, regenerate the full banks and run the independent decoder. The optional archive argument verifies the original My Passport byte ranges.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.source_orientation.measure
python3 -B model/candidate_laws/mamenas_visser/openwave/row_22/source_orientation/verify.py
```

Use `--archive '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'` for USB verification.

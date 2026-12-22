# A measurable phase on two routes with one public record

Two simulated stations compared the two directions of a triangle after the actual marked material arrived through its gateway. Both directions used the same three appointments, sign word, success indicator and final home address. On the supplied coherent controller the joint return retained a fringe. A private orthogonal direction record removed it even when the public decoder discarded that tag. [Protocol](DESIGN.md) · [Detector and calibration counts](records.json.gz)

| Shared comparison | Result over both stations |
| --- | ---: |
| Largest observed difference between fixed-direction public bins, per original start | 0.00001286 |
| Smallest simultaneous lower bound on all-positive coherent X | 0.99790 |
| Coherent X with only the middle pulse active | [0.44075, 0.79607] |
| Independently forecast X for that middle-pulse word | [0.43771, 0.79875] |
| Largest resolved lower bound on absolute Y on the writer bench, with the phase plate off | 0.16366 |
| Upper bound on absolute Y on the level‑13 archive material, with the phase plate off | 0.00109 |
| Largest upper bound on absolute fringe with the private direction record | 0.00326 |

Except for the first row, the table uses simultaneous 99% count bounds. Each setting kept 17,179,869,184 original simulated starts, including every work outcome, failed commissioning and unsuccessful move. Both gateway signs were counted separately, with at least 7,446,254 terminal arrivals in every signed cohort. These are seeded draws from the finite instruments. The USB replay rereads the two recorded sweeps for the eight archive preparations and checks their prior accession. Five pairs had a triangle with two documented clear neighbours. Both work-writing pins and their matched-posting vacancies were eligible. [Gateway and archive evidence](../transported_phase/README.md) · [Independent decoder](verify.py)

## What the two observers compared

Each retained contact keeps the marked and clear sectors distinct and applies the booked local turn to both moved stocks. The full selected sign-and-move operator is scalar times the exchange followed by those turns. The squared scalar is one quarter, independent of the states of the two stocks and any spectator. Both completed paths return the mark to its original port and exchange the same two clear hosts. For a fixed public sign word, the conditional operations therefore differ only in the accumulated turns on the three stocks. [Selected move operator](../encoded_cycle/README.md) · [Three-port acquisition](measure.py)

If the forward and reversed routes act by $U$ and $V$ on the same input $\rho$, the coarse-record fringe is $\operatorname{tr}(V^\dagger U\rho)$. The common terminal permutation cancels. On these independent input stocks the fringe is the product of three complex overlaps. The stations measured the real and imaginary parts of each overlap on separate banks with a supplied controlled relative-turn analyzer. Multiplying the three measured intervals predicts both held quadratures. With only the middle pulse active, the marked stock has overlap one. The two clear hosts then account for the entire measured attenuation.

On the writer bench, the supplied clear references have complex polarization. Their independently read overlaps account for the nonzero unplated Y, including the largest resolved case on a matched-posting vacancy. The archived materials in this comparison are real in the registered frame. Their unplated Y stays within the stated bound. The level‑13 case at source 671096470 also gives a negative unplated X near −0.0602 on the minus-plus-minus word at both stations and both gateway signs. Its independent factors locate that negative sign on a clear host. The supplied positive and negative quarter plates give opposite calibrated shifts on the resolved coherent returns.

## Finite implication

The supplied controller withholds intermediate addresses and uncomputes the internal routing register before the two-arm read. An independent orthogonal direction tag multiplies the cross term by the overlap of its two record states, which is zero. Discarding the tag from the public table leaves that zero intact. The counted differences therefore establish phase access under the tested common record. The earlier sharp gateway and coded-odd work records still precede the whole comparison.

The complex phase of the measured return depends on the full material in the two routes. The next comparison holds the clear hosts real to test for a phase carried by the mark. A cubic character assignment also needs an independently established cyclic transport. [Finite cyclic-holonomy theorem](../../../../../../Lean/Screen/HolonomyInterference.lean) · [Odd-link work](../transported_fusion/README.md)

## Replay

Run both commands from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.shared_route_record.measure
python3 -I -B model/candidate_laws/mamenas_visser/openwave/row_22/shared_route_record/verify.py
~~~

Add the option below to the acquisition command to verify the original USB bytes.

~~~sh
--archive '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'
~~~

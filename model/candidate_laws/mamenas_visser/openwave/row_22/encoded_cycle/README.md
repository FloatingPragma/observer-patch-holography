# Can a second triplet carry a cubic phase reference?

Two simulated stations kept a second triplet as a reference while the first followed a booked triangle. They tested every sign word in both directions on the work-writing pins and the five eligible level‑13 faces from My Passport. The reference survived when both triplets followed the same word, and the independently calibrated inverse restored the return reading. The trace-pair readings separated every word from every value required for a nontrivial cubic phase difference in this encoding. Combining the same measurements excludes cubic phase differences for the unequal-word pairs on each tested face as well. [Design](DESIGN.md) · [Full reference and material counts](records.json.gz)

| Shared record | Result |
| --- | ---: |
| Booked words per station on the two pins and five archive pairs | 112 |
| Additional matched-posting vacancy words per station | 32 |
| Smallest simultaneous 99% gap from a calibrated cubic-phase return probability | 0.002225 |
| Largest simultaneous upper bound on a change in the actual material controls | 0.000334 |
| Distinct word pairs per station, using the same face on both copies | 1,080 |
| Smallest simultaneous lower angular gap for unequal words | 0.01165 rad |

The gap is a difference in probability, after allowing for counting and sampler rounding in both the route and the comparison standard. All eight archive pairs were reread from the original USB byte ranges. Five had two clear neighbours on a carrier face. The other three remain in the eligibility record. Each new bank starts with enrolled material at the receiving apparatus. The previous archive and writer receipts retain the original gateway starts and work codes. The two original gateway signs are separate in the actual-material comparison. [Gateway and USB provenance](../transported_phase/README.md) · [Independent count decoder](verify.py)

## What the stations read

The separately prepared trace-pair standard is a coherent equal superposition of the three matched Cartesian pairs. The stations compare a parked trace pair with the result of sending one half around the triangle. Their detector records return or complement. Every route failure leaves the booked step, sign and sector outcome in the receipt. The exact local move identity checks that a specified retained sign and successful sector exchange applies the calibrated one-port turn to the moving triplet with probability one quarter, even when it has a spectator. The standard's transport calibration therefore applies to the same marked-sector branch on a work-writing arrival. The standard and the writer material have different preparations. [Full move-operator check](measure.py) · [Earlier spectator transport test](../native_separation/DESIGN.md)

On separate runs the stations exchange-test two copies of the actual arriving material from the same gateway sign. Co-travel and the calibrated inverse give the parked overlap within the bounds in the table. If the actual source changes under a single traversal, the parked copy reads that change through its exchange sign. The reference tests use the same real booked turns and terminal detector throughout. All detector counts are seeded draws from the finite instruments. [Closed-route and inverse-pulse precedent](../closed_route/README.md)

## Finite implication

A real proper triplet rotation of angle $\theta$ has eigenvalues $1,e^{\mathrm{i}\theta},e^{-\mathrm{i}\theta}$. The trace-pair return with one member parked has probability $(1+2\cos\theta)^2/9$. For one copy, or for the tensor square of the same operation, every eigenphase ratio has an exponent of absolute value at most four. A nontrivial cubic ratio therefore requires $k\theta\equiv\pm2\pi/3$ for some $1\leq k\leq4$. In $[0,\pi]$ this gives the seven angles $\pi/6,\ 2\pi/9,\ \pi/3,\ 4\pi/9,\ 2\pi/3,\ 5\pi/6,\ 8\pi/9$. Each has a separate known-angle control. Every held route interval excludes all seven return predictions. Thus an invariant encoding of either tested operation cannot supply the proposed cubic eigenphase ratio on these words. [Cyclic-phase theorem](../../../../../../Lean/Screen/HolonomyInterference.lean)

The saved split measurements also bound unequal words on two independent copies of the same face. Every allowed split probability is above $1/9$. Since $\operatorname{tr}R\geq -1$, the positive square root recovers the angle by $\theta=\arccos[(3\sqrt p-1)/2]$. For turns with angles $\theta_a,\theta_b$, the phase differences of their tensor product are $k\theta_a+l\theta_b$, with $k,l$ each between $-2$ and $2$. Combining the two measured angle intervals excludes every nontrivial cubic phase modulo $2\pi$ for all 1,080 distinct pairs per station. The simultaneous count bounds apply to the reused intervals across all pairs. This implication uses the product of independent recorded branches. Reference persistence was tested directly for matched words. [Unequal-word inference from the saved counts](verify.py)

The trace measurement is insensitive to a common scalar phase and to the sign of the rotation angle. Coherent superpositions of different address histories and interacting copies fall outside the tested tensor operation. A source-generated cyclic transport in such an encoding remains open. The writer's binary link work retains its own scope. [Finite binary work result](../transported_fusion/README.md)

## Replay

Run both checks from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.encoded_cycle.measure
python3 -I -B model/candidate_laws/mamenas_visser/openwave/row_22/encoded_cycle/verify.py
~~~

Supply the original archive path to the acquisition command to verify its byte ranges.

~~~sh
--archive '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'
~~~

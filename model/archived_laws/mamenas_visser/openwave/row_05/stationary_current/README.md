# Can a stationary face polarize a separate detector?

OpenWave’s published M10 magnetic-moment cell is **Untested** on its Interval Echo pin. The local Mamenas–Visser result is **Open**, with a **HOLD** decision for full credit. Both simulated observers can resolve a conditional fourth-port spin difference of about **+0.0048**. The same signed hit-and-spin numerator occurs for either source hand. Different source-return rates account quantitatively for the reading. The complete fourth-port record, including every intervening native service sign, carries exactly zero information about the orbital launch hand on this source family. [Official criterion and public cell](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#oph-m10) · [Scoped decision and baselines](../submission/CLAUSES.md) · [Run design and development choices](DESIGN.md)

## What both stations measured

The level-13 charged-family tag was admitted with probability 0.999997835. The two source appointments required 163 and 131 offers. On the outward face (0,5,1), an instrument placed one donor among three equivalent positions and recorded its cyclic hand. An equal mixture of the calibrated circular tag component and its conjugate removed its net spin. The host and separate port 7 began in the orthogonal axial stock. A source analyzer tested a chosen complete launch ray. A spin-one polarimeter at port 7 pointed along the outward source-face normal. The source analyzer retained its donor-component calibration. The terminal joint read was made on distinct registers. All four sites were in the first triplet. A posted comparison sign selected the registered identical two-endpoint rotations. The self-comparisons used separate pure standards. [Candidate implementation](../../../candidate.py) · [Enrolled preparation](../../observer_metrology/electron_spin/README.md)

The two boundary offers (0,7) and (1,7) were followed by the internal offers (0,5), (5,1) and (1,0). A second calendar began with the three internal offers. The return verifier was independently set to either circulating source ray, so both launch hands could be compared on the same apparatus. The following measurements used the fixed positive verifier.

| Measurement after the two boundary bookings | Finite prediction | Station 1 | Station 2 |
| --- | ---: | ---: | ---: |
| Source-return probability, positive minus negative launch | +1/3 | +0.333301 | +0.333332 |
| Joint signed spin times source return, per admitted launch | 0 | −0.000009 ± 0.000781 | +0.000035 ± 0.000781 |
| Exterior signed spin conditional on source return, positive minus negative launch | +0.0047603 | +0.004776 ± 0.001552 | +0.004884 ± 0.001553 |

Each of the two input hands has **−0.001074025** expected signed hit-and-spin per admitted start. Their expected return fractions are **0.487578927** and **0.154245593**. Dividing by these two fractions gives −0.002202772 and −0.006963086. The source and exterior joint record also retains all misses. The registered receiver by itself has equal probabilities for the two hands at every appointment. The fixed-verifier conditional difference vanishes under phase erasure and when only the active endpoint rotations are parked. An independently planted exterior circular standard resolves both polarimeter signs. [Fixed-verifier probabilities and counts](crossed.json) · [All fixed-verifier banks](crossed-counts.json.gz)

At twelve offers, returning each launch to **its own** ray gives −0.016750 and −0.017211, with simultaneous radii below 0.01280. The same analysis of the phase-erased stock gives −0.016730 and −0.016757. Holding either verifier fixed gives an exact zero launch-hand difference. The two different return tests select different subensembles even after the dynamics has erased the launch bit completely. [Matched-return records](results.json) · [All original-start banks](counts.json.gz)

The precision repeat used 2²⁹ original attempts per station and fixed setting. The experiment selected its precision from the calculated two-booking effect, with fresh development draws. The other settings used 2²³ original attempts. Counts are finite multinomial simulations of complete categorical instruments. All source refusals, all three launch outcomes, every service-sign word, return hits and misses, and all polarimeter outcomes enter their banks. Quoted joint widths use the family error 0.01 across the declared summary comparisons. The operational contrast is dimensionless.

## Which information survives a sharp comparison?

On any number of same-sector ports let \( |j,c\rangle \) denote one donor \(c\perp h\) at site \(j\), with a common pure host \(h\) elsewhere. The two launches have coefficients \(a_j\) and \(\bar a_j\) in this position basis and the same material donor. A SWAP sign on a concrete pair \(i,j\) is measured on the retained stocks.

* A positive sign replaces both coefficients with \((a_i+a_j)/2\). The two pure self-standards give zero contrast on this branch, so the native endpoint turn is identity. The coefficients on the partner launch remain conjugate on any all-positive tape.
* The first negative sign delivers \((a_i-a_j)(|i,c\rangle-|j,c\rangle)/2\) before the active turn. Reversing the launch conjugates the scalar. The squared norms, the two unnormalized output densities and their subsequent common readings agree. The same branch-dependent service and any later common instrument preserve this equality.
* On the all-positive branch a one-port observer sees only the donor and host weights \(|a_j|^2\) and \(\sum_k|a_k|^2-|a_j|^2\). Those weights agree under conjugation. Thus **any one-port POVM and any decoding of the full posted sign word** give equal probabilities, even when the offer choices depend on that common history. The result applies separately at each calibrated donor component and passes to their stated mixture. An external apparatus with its own orbital phase reference at several addressed ports changes the accessible observation.

The best common joint detector acting on the entire retained four-port material and public word has trace distance \(D=\sqrt{(\sum |a_j|^2)^2-|\sum a_j^2|^2}\), evaluated on the sole all-positive branch. This includes its probability without renormalizing a rare word. The two donor polarizations have orthogonal one-donor subspaces, giving the same formula for their equal mixture. On the boundary-first calendar, the exact \(D^2\) values at zero through three offers are **1, 2/3, 1/6, 0**. After the third positive averaging the four amplitudes are one scalar times a real sign vector. On the internal-first calendar, the first sharp sign erases the hand completely. Equality holds for every later common observation, including joint source and exterior readouts at 642 offers. The operator regression checks all branches against their exact distances. [Rational certificate](orbital.py) · [Physical word comparison](test_current.py) · [Formal scalar identities](OrbitalErasure.lean)

## The current budget on a prescribed clock

For a sharp transposition \(F\) the unread edge blocks stay orthogonal after the identical endpoint turns. Their Hilbert–Schmidt norms are preserved separately. This gives the exact purity loss on one independently repeated calendar step,

\[
 {\rm tr}(\rho^2)-{\rm tr}(T_e(\rho)^2)
   = \tfrac14\|[\rho,F]\|_{\rm HS}^2 .
\]

For a source-face contact the signed cyclic meter \(J\) obeys \(FJF=-J\). Its expectation uses only the off-diagonal parity blocks. Cauchy–Schwarz gives \( |\langle J\rangle|^2\leq \|J\|_{\rm HS}^2 [ {\rm tr}(\rho^2)-{\rm tr}(T_e(\rho)^2)]\). Here \(\|J\|_{\rm HS}^2=48\) on the four-qutrit patch. Summing those bounds over the internal appointments bounds the accumulated squared pre-contact currents by the total two-copy purity loss times 48. This holds on any predetermined tape with independent service signs per copy. A nonzero fixed magnitude at infinitely many internal appointments is therefore impossible for this meter and instrument. It does not bound a continuously repumped source or a differently synchronized observable.

On the positive launch just before the third offer, the source has current 1/3. The two-copy purities before and after that internal contact are 0.2151627 and 0.1541326. At offer 642 the purity is 0.0151515 at the recorded precision, and the source and exterior launch-hand differences vanish. Two-copy SWAP banks used independent source copies and service outcomes for every fixed calendar. [Acquisition and instruments](measure.py) · [Word and purity data](results.json)

A stationary magnetic-dipole inference requires an actual static field on a resting source and the gyromagnetic and Larmor clauses on the same preparation. The OPH Pauli implication additionally identifies the charged spatial doublet, physical covariant momentum commutator and kinetic generator. This source and its local spin meter do not establish those premises. [Finite Pauli implication](../../../../../../Lean/EventAlgebra/PauliMinimalCoupling.lean)

## Replay

From the repository root, run the short count and rational checks with standard-library Python.

~~~sh
python3 -I -B model/candidate_laws/mamenas_visser/openwave/row_05/stationary_current/headline.py
~~~

The acquisition modules use the repository’s Python scientific environment.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_05.stationary_current.measure
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_05.stationary_current.crossed
~~~

From `Lean/`, run `lake env lean ../model/candidate_laws/mamenas_visser/openwave/row_05/stationary_current/OrbitalErasure.lean`. The [source inventory](SOURCE_FILES.sha256) gives the exact files used in acquisition and interpretation.

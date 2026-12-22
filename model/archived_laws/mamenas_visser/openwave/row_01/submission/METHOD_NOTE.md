# OW-01 · Electric readout of the entire adaptive history

\[
p_{\rho}(h)=p_{\bar\rho}(h), \qquad
d_{\rm TV}(P,Q)=\tfrac12\sum_h|P(h)-Q(h)|.
\]

**Scope**: Finite Mamenas–Visser \(Q_p=0\) repair records obtained using real preparations of the ancillary stocks, real instruments and classical feedback. The computed three-contact record also contains both delivered sectors and the calibrated regional sector impulse. The development calculation and seeded draws describe model observers.

## What is being measured

At each of the twenty faces of a released circular texture, earlier observers interfered the two orientations of a controlled cyclic permutation on three fresh port stocks. They combined visibility, purity and signed phase readings to resolve winding +1 or −1 after the 90th booking in each of two laboratories. The opposite sign is the complex-conjugate relaunch. A closed triangulation with nonzero edge overlaps has integer total phase winding because oppositely directed internal edges cancel. At launch these preparations gave ±2. Conservation through arbitrary repairs would require more. [Parent experiment and uncertainty](../README.md) · [Closed-surface proof](../FaceWinding.lean) · [Conjugate releases](../retained_winding/README.md)

On each of the two archived 90-booking tapes the source can be replayed to make the required copies. The pure-ray release construction is fixed by the original rotations and sector history. Set the three sites to the first oriented face (0,5,1). At a booking, compare independently reproduced conditional one-site stocks with copies of themselves (the AA and BB bits), and retain the measured crossed pair and any entanglement with the third site. The crossed SWAP sign chooses the forward or backward edge for the next booking. Each end commits its delivered sector. After three bookings a single run contributes one record of all sign triples, all sector pairs, the regional and complementary rotor impulses, and a terminal detector outcome. The ensemble measures electric winding only if the same signed material sources a calibrated electric interaction. [Source replay](../separated_caps/__main__.py) · [Rotor measurement](../../observer_metrology/charge/balance.py)

## Finite implication and source attachment

In the Cartesian basis the registered seam turn is real. With \(D\) real skew and \(Q=0\), \(i\theta[i s\Gamma+s^2(i/2)[D_a,D_b]]\) is real skew, as are its generator factors before exponentiation. The SWAP Kraus factors \((I\pm F)/2\) and sector effects are real. For any record-dependent real product \(K_h\), the unnormalized outputs on \(\rho,\bar\rho\) are complex conjugates, so their traces agree. Normalizing on a positive-probability record preserves conjugacy. Reproducing a one-site stock, taking partial traces, appending real ancillas, or selecting the next operation or stopping from the public record preserves the induction. Thus even a history-valued nonlinear estimator, including any current deduced from these recorded letters alone, has the same law on the conjugate pair at any finite stopping horizon. Common real classical random settings may be conditioned on and averaged. A retained complex reference, a different physical current coupling, or a comparison of a different pair of preparations requires its own test.

The computation in [measure.py](../record_charge/measure.py) builds the turns directly from the candidate in **turns**, computes self-plus \((1+\mathrm{tr}\rho_i^2)/2\) on fresh conditional pairs in **branches**, and propagates the actual crossed projection and booked sector on the retained stocks. If the sector flags differ, the two final label assignments distinguish the swapped and unswapped terms. This justifies retaining a 27-component qutrit vector plus the three sharp flags. The full \(6^3\) check applies the uncompressed projector and both sector Kraus maps. Positive-event truncations at \(10^{-14}\) inside a branch are numerical; total missing mass checked to absolute tolerance \(10^{-12}\) and the algebraic equality above is exact. **complete** appends the two calibrated impulses \(2n_1(R),2n_1(R^c)\). Each unmarked signed texture is entirely in sector 0. The rotor gain is separately verified on zero and a single mark. [Full-register regression](../record_charge/test_record.py) · [Candidate seam operators](../../../candidate.py)

| Matched detector | TV, lab A | TV, lab B | What observers can infer |
| --- | ---: | ---: | --- |
| All native signs, delivered sectors, two impulses | 0 | 0 | Same record probabilities for opposite winding. |
| Add real linear reference | 0 | 0 | The two signed stocks remain indistinguishable. |
| Add a fixed circular reference | 0.317483539474 | 0.318556356048 | Access to a complex phase standard distinguishes these polarizations. |
| Real native read; one independent sector mark planted | 0 | 0 | The meter sees a full two-tick impulse at the first region with probabilities 0.297039260505 and 0.296903226914; otherwise the complement receives it. |
| Axial traceless quadrupole \(Q_p=\pm(\hat v_p\hat v_p^\top-I/3)\), no mark, record alone | 0.012162690143 | 0.011084444856 | Both sign choices break the native conjugate-history equality. The rotor still reads zero. |

Changing every first-triplet quadrupole together preserves proper icosahedral covariance \(Q_{gp}=R_gQ_pR_g^\top\) and changes the law. The fixed circular detector is another instrument. Neither is a measurement of signed electric current on the two unmarked native textures.

The archive records every nonzero resolved word with model probability, joint linear/circular plus probabilities and simulated circular plus/minus counts. Each arm has \(2^{20}\) independent multinomial draws per lab. To compare counts against the probabilities without the positive bias of empirical total variation, the offline check picks the event of words with greater probability in the first *model* (difference threshold \(10^{-10}\) on rounded inputs), then checks the two-sample frequency difference. The common radius \(\sqrt{2\log(2\cdot32/.01)/2^{20}}<0.00410\) covers all 32 tests with at least 99% joint coverage under the sampling model. The predicted TV uses the entire outcome alphabet. The linear-only panel is an exact calculation; there is no independent linear count bank. Every launch in this test reaches a fixed three-booking stop. The upstream winding arm and its failed visibility stops remain available. [Word bank](words.json.gz) · [Offline calculation](headline.py) · [Parent visibility controls](../results.json)

## Calibrations, selections and decision

| Choice | When and why fixed | Effect on an award |
| --- | --- | --- |
| Candidate core, sector meter and real Cartesian basis | Inherited from separate law and charge metrology; the physical sector coupling and reference gain are supplied | Measured sector impulses are legitimate material readings; an electric role for winding requires a source join. |
| Circular textures, ninety-booking stop, conjugate relaunch | Selected from earlier known winding results | Reproduces a known opposite-winding pair, with no blind particle discovery. |
| Face, adaptive rule, lengths and seeds | Development settings proposed to test whether stored history supplied a missing sign; proof covers every finite real schedule | Does not tune the sign symmetry. |
| Circular reference, ±1 quadrupoles, planted marker | Explicit target-aware counterexamples and calibrations in the design | Establish separate detector sensitivities only. |
| A physical coupling, putative electron, split criterion | No electric coupling or electron identification fitted | Both full-credit premises remain open. |

**Decision.** The two released geometric signs and the finite obstruction are established for their stated sources and instruments. The stronger electric-current interpretation, conserved through material splitting, is open. The past review's carrier-alphabet objection therefore persists for the separate one-marker electric reading. [Current per-clause disposition](CLAUSES.md) · [Recorded timing](PREREG.json)

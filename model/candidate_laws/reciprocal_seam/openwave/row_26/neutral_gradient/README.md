# A neutral vacancy tests an endpoint energy difference on the weighed chamber

Owners 249 and 242 can check whether changing the weighed source tilts a neutral matter guide between them. They count which of their homes is empty after a release from observer 254 and compare the two counts. Opposite exchange-parity preparations separate a linear change in endpoint energy from an arbitrary energy offset on the middle home. On the registered electric and exchange laws the source changes the electric flux arriving here. Its contribution to every neutral vacancy probability is **exactly zero at every exposure**. The comparison detects both signs of a deliberately imposed energy tilt. [Finite replay](experiment.py) · [Results](result.json)

## Prepare and read the same two exterior contacts

Use the tagged chamber at 52–40, release `20261203-electric-seams-v1`, cut `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The earlier local balance supplies the source contrast of **0.01440475862648** contact units. The original counted and calibrated source preparations and activated electric faces carry over. At the third field appointment the change of the incident squared flux per unit of weighed source energy is exactly **7/59049**. The checked appointments 0, 3, 6 and 8 cover 30 sharp source outcomes and 72 distinct signed incident flux values. The appointment labels order the preparations. [Source weighing](../exterior_stock/README.md) · [Charged directional comparison on these contacts](../../gravity_submissions/vacancy_direction/README.md)

Observer 254 initially holds a vacancy. Owners 249 and 242 hold positive colour singles. On separate bonds 249 exchanges its stock with the neutral weak single at 251, and 242 with the neutral weak single at 243. Both moves are full dressed exchanges. Each writes minus one flux-third on the bond oriented from the guide end toward its donor. The source arms use identical moves after the chosen face appointment; the central guide fluxes are untouched. The mounted archive confirms all four booked edges are live and reciprocal. The original thirteen receiver rows cover four of these owners; the [additional donor row](donor_243.json) records the fifth. The chamber weighing concerns the source before these common instrument operations. Their actuator work has no independent calibration as gravitational mass. Both donors then park their contacts. Only 249–254–242 is open to material exchange in the release.

Write L, C and R for the vacant home at 249, 254 or 242. Initially it is at C. Choose either end with probability one half. Measure dressed exchange parity on that contact and retain its sign, including both outcomes. Either sign occurs with probability one half on either contact. For parity sign z, the resulting mixture is equiprobable between the normalized pairs (C + z L) and (C + z R). This is a local preparation and a comparison of grouped records. Release both contacts, then count vacancies at the three owners and report D = P(L) − P(R). Independently, fresh single neutral contacts register their transferred fraction u = sin²(t/2) for the same local exposure, using the zero-to-first-maximum branch. The comparison assumes reproducible matched pulses in the two guides and in the reference. No common clock origin enters. These are commissioned instruments computed on the archived carrier. This replay records predictions of the finite law, without generating a new count sample.

## Why the registered electric response cancels

A native dressed swap changes signed flux by the difference of the two exchanging charges. All three possible vacancy words have charges zero at every guide home. Thus every swap changes the material word while keeping every flux fixed. On this sector the strict repair also leaves each word alone between exchanges. For a sharp electric history the Hamiltonian on the three vacancy positions is

$$
H(f)=\begin{pmatrix}
17/2&-1/2&0\\
-1/2&17&-1/2\\
0&-1/2&17/2
\end{pmatrix}+c(f)I .
$$

Each occupied–vacant edge costs 8 load units plus 1/2 for the diagonal part of exchange. The term c(f) is the common electric energy. A scalar adds only a phase. Consequently every vacancy and parity probability is the same for every sharp electric history. Mixtures over the reweighed chamber words preserve the equality. A measured electric-field histogram can vary between arms and the guide still gives the same distribution of position records.

The factorization also applies to an arbitrary finite guide with one common charge on its active vertices. The native equal-charge label groups are (0,4), (1,2,3) and (5,6). Every swap inside any group preserves its edge flux, and the vacancy–double repair never fires within one group. A field advance independent of the probe acts on the field alone. Local material detectors or clocks confined to that group have the same record distributions conditional on each common guide preparation and dwell. Induction over the instrument history extends the equality to adaptive bookings chosen from those material records. This covers fixed material contacts and reproducible local exposures. Conditioning the bookings on the varying external flux, changing the pre-existing guide preparation between arms, exchanging stocks across its boundary or using the light travel time as a readout gives a different experiment. [Native comparison implementation](../../../electric.py) · [Scalar commutator and detector identity](NeutralGradient.lean)

## A signed sensitivity check with an exact scale

Allow an additional site-diagonal energy V = diag(vL, vC, vR) while keeping both exchange elements and the reference fixed. Let X = diag(1,0,−1). For either measured parity z the signed vacancy probability starts at zero with zero slope. Its second derivative is −tr(ρz[H,[H,X]]). Direct matrix multiplication and u = t²/4 + O(t⁴) yield

$$
\lim_{u\to0}\frac{D_z}{u}=-z\,\frac{v_L-v_R}{2},
\qquad
\lim_{u\to0}\frac{D_{-}-D_{+}}{2u}=\frac{v_L-v_R}{2}.
$$

The central energy and any common offset cancel exactly. The identity is independent of the common stationary load cost on both ends. Comparing the final quotient between source arms therefore recovers the **change of the endpoint energy difference**, with the displayed factor of two, in the independently calibrated exchange units. The opposite parity changes the sign even though the starting vacancy populations are identical. The comparison tests the specified potential contribution to the material records.

As a finite sensitivity control, add V = diag(1,0,−1) and then reverse it. At exposure t = 1/64 the exact matrix evolution evaluated numerically gives the normalized scores **+0.9955844824** and **−0.9955844824**, against zero on the unmodified law. The limits are +1 and −1. The inserted control is a diagnostic change of generator. It establishes sensitivity to a site-energy gradient; it supplies no gravitational interaction to the registered law. The observation uses statistical probabilities, so finite physical counts would require stated preparation errors, clock calibration and sampling intervals.

## Boundary for OW-26

Within this material booking a remote source cannot produce a nonzero effective endpoint tilt solely through the electric flux entering the unchanged same-charge exchange law. A longer pulse, additional source words or better counting cannot recover such a tilt here. The source-induced charged deflection reported on these same two receiver bonds is therefore insufficient to establish universal free release. This is a statement about this detector. The three owner addresses do not establish a proper radial direction or a map from a vacancy to a freely falling massive reflector.

A discriminating next comparison would date echo returns from a moving material reflector at both candidate endpoints with a calibrated observer clock, register that reflector’s material detections and measure the same baseline independently across the two source arms. The geometric measurement can change through clock rates or distances even if all the neutral vacancy records coincide. Distinct endpoint readings (or a finite source-to-radar theorem) and an independently derived coupling are still needed to infer gravitational acceleration. OW-26 stays open on native Reciprocal Seam.

Run from the RER root.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.neutral_gradient.experiment --verify
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_26/neutral_gradient/NeutralGradient.lean)
~~~

For the archived ports and donor, pass `--archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam"` to the Python command. The formal checks are `OPH.NeutralGradient.scalar_invisible` and `OPH.NeutralGradient.short_pulse`. The symbolic derivation and the numerical finite-exposure control use separate computational routes.

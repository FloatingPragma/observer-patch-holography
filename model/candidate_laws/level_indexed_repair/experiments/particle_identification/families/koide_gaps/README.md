# Can three measured gaps fit Koide if the energy zero is unknown?

**Three ordered lines separated from the lightest by $d$ and $D$ can represent three positive Koide masses, up to a common scale and energy offset, exactly when $D/d>7+4\sqrt3\simeq13.9282$.** Below that threshold no choice of mass zero works. Above it exactly one choice works, so fitting that zero to three lines does not independently validate the mass relation.

Ada and Bea’s four calibrated Level 202 optical peaks fail this test for every triple in either frequency orientation. The same paid spectrum also shows how easily a triple chosen *after* looking at the other peaks can pass. These are optical transitions of the mounted radial chamber. The readings test a proposed mass interpretation without assuming that the transitions belong to charged leptons. [Measured optical bands and source controls](../../../../openwave/MEASUREMENTS.md#ow-31--which-bands-and-nodes-were-predicted) · [Koide face theorem](../../../../../../../extra/koide_identity_from_positive_c3_face_circulants.tex)

## Why the gap ratio is decisive

Choose the frequency unit so that the three proposed masses are $x,x+d,x+D$, with $0<d<D$ and $x>0$. The Koide quotient is $K=\sum m_i/(\sum\sqrt{m_i})^2$. It decreases strictly with $x$ and approaches $1/3$. Indeed, the logarithmic derivative is $3/(\sum m_i)-(\sum1/\sqrt{m_i})/(\sum\sqrt{m_i})$. With $a_i=\sqrt{m_i}$, its negative sign follows from

$$
(\sum a_i^2)(\sum 1/a_i)-3\sum a_i
=\sum_{i<j}\frac{(a_i+a_j)(a_i-a_j)^2}{a_i a_j}>0.
$$

Thus a positive solution of $K=2/3$ exists precisely when $K(0)>2/3$. This says $d+D>4\sqrt{dD}$ and gives the threshold above. Equality makes the lightest mass zero. If the sign of the calibration is unknown, test both choices $d=b-a$ and $d=c-b$ for the ordered measured lines $a<b<c$, with $D=c-a$ in each case. If an independent transition or work standard fixes $x$ as well, the unique fitted zero is a prediction it can challenge.

**A withheld laboratory comparison.** Taking the muon and tau masses as independently measured positive energies fixes the zero. Koide then predicts the lighter root $m_e=[2(\sqrt{m_\mu}+\sqrt{m_\tau})-\sqrt{3(m_\mu+m_\tau+4\sqrt{m_\mu m_\tau})}]^2$. The tabulated central values give **0.5108708 MeV** in units with $c=1$. Allowing each heavier mass independently to move by its quoted uncertainty gives **0.5105752 to 0.5111665 MeV** with outward rounding. The held electron reading, **0.51099895 MeV**, lies inside. Over those intervals the lighter root decreases with the muon mass and increases with the tau mass: in $\sum m_i-4\sum_{i<j}\sqrt{m_i m_j}=0$ the partial derivatives in the electron and muon masses are negative, and the tau derivative is positive. The quoted ranges are a rectangular sensitivity test. This comparison uses laboratory inputs; it would become an OPH mass prediction from two heavier branches only after their independent identification and absolute mass calibration on the law. [Published mass inputs](../flags/aliases.py) · [PDG 2025 lepton summary](https://pdg.lbl.gov/2025/tables/rpp2025-sum-leptons.pdf)

## Score on two paid optical books

The source-present sample has 131,072 signed measurements per observer. The previously selected four bands pick out bins **6828, 9217, 10323 and 10924**. The largest achievable $D/d$ over their four triples and both orientations is $4096/601\simeq6.82$. Even independent perturbations of **153 Fourier bins per peak** cannot give a fit. At 154 the reversed triple 10924, 10323, 6828 can enter the allowed range by shifting the outer values down and the middle up. In general, for $k=7+4\sqrt3$, the largest possible $D'-k d'$ under independent bounded shifts of size $e$ is $D-k(d-2e)$, as long as the order stays fixed. This is a sensitivity margin on the recorded bins; assigning a physical line center within that margin requires a line-shape and sampling calibration.

| Peak selection | Triples | Positive frequency-to-mass scale passes | Reversed scale passes |
| --- | ---: | ---: | ---: |
| Four independently selected source-present peaks | 4 | 0 | 0 |
| Every resolved source-present peak | 8,436 | 624 | 269 |
| All three source-empty peaks (9, 14, 47) | 1 | 0 | 0 |

For example, selecting bins 11286, 11521 and 15689 retrospectively gives spacings 235 and 4403 from the first peak. An offset placing that first mass between 2.844 and 2.845 bin units gives an *exact* Koide fit by continuity. These counts describe one deterministic peak list under an established detection threshold; they are not discovery probabilities. Ada and Bea receive the same encoded spectrum on their own paid books. Several physical transitions may contribute to a single peak. [Signed pages](../../../../openwave/chamber/signed-pages.json) · [Peak reader](../../../../openwave/chamber/verify.py)

## A separate bound for the measured flag operation

On the complete Level 202 geometry, each of 60 unmarked two-contact releases advances by two places on its enrolled five-sector ring. Under a lossless coherent lift, the measured sharp permutation and proper-turn covariance give the three ordinary-vector copies relative phase residues **0, 2 and 3 fifths of a turn**. An assignment of these phases to rest energies also needs a common proper duration, an affine energy conversion and preparations of the same freely propagating charged modes. [Physical flag readings and lift assumptions](../flags/README.md#does-the-measured-operation-predict-the-lepton-mass-gaps)

Allow any common energy zero and any integer winding of each phase. A Koide triplet requires a total span of at least **18 fifth-turns (3.6 turns)**. In fifth-turn units a positive first gap of at least two would require span greater than 27. The only unit first gap runs from residue 2 to 3. The remaining residue 0 allows spans 3, 8, 13, 18, … from the low endpoint. The first passing lift is **2, 3, 20**. Its positive lightest mass, in units of the energy corresponding to a fifth-turn, is between 0.00886 and 0.00888. Thus a common energy band below the stated span would independently exclude even unnamed positive Koide masses on *this* lift. Testing three specified terrestrial masses imposes a stronger condition. The experiment measured the landings; a rest-phase readout of the same object remains open. [Empirical-mass alias test](../flags/aliases.py)

Run `python3 -IB read.py` with NumPy and SciPy. It decodes both observers’ signed pages, repeats the established peak selection, checks the width cutoffs and offsets, and matches the endpoints for all sixty Level 202 two-contact flag releases. [Reader](read.py)

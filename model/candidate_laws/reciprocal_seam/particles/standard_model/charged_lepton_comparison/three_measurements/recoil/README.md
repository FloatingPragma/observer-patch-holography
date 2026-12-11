# Recoil after three local frequency readings

A source identifies one negative birth product. Three neighbouring owners apply the same signed impulse and compare how much work they do and how far the charge moves. The three excited lines of an isolated twelve-port cell give **three resolved inverse recoil slopes in the ratio 1 ∶ 1.08541020 ∶ 2.61803399** on this guide. The readers can distinguish the three preparations. A held impulse and a later reading of the original frequency rule out interpreting these slopes as three sharp rest energies here. [Sharp Collider replay and detector records](readings.json)

## Source and apparatus

On Level 202 face 4096602096 the original lower-Z copy is at owner 1365534115. The three guide stations are offsets 1365534112, 1365534480 and 1365534656. Their two enrolled gateways join ports 8–10 and 3–0. We reran the archived fixture reader against the mounted radius-7904 data and recovered the deposited fixture byte for byte, SHA-256 `8f67cccf80e33fa793841a3572e2fbfdb9edb627eca0a8fce3de036b60158a38`. This verifies the birth, tagged terminal copy and all six rim links. The manifest of release `20261203-electric-seams-v1` has SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. [Archived source and receipt reader](../../material_return/fixture.py)

On fresh copies the Collider replays all four strict birth branches. The source loads the unique stock of charge −3 thirds and parks its neutral partner. Three remote colour thirds and a prepared half winding balance both active gateways. Each crossing changes its outward field from −3/2 to +3/2. At each station the sum of all seven squared fields is 19/2 and every owner satisfies Gauss's law. Both reverse crossings restore the complete word. Native contacts exchange the stock with unit amplitude. The signal calculation uses these three owner and field readings with twelve coherent port addresses per owner. Face advances and other bookings are parked. [Native replay](source.mjs)

A coherent first splitter and a half exchange on the second gateway prepare equal amplitudes at the three stations. The middle station temporarily routes port 10 through port 2 to port 3. The phase plates remove the known splitter phases. The same frequency filter at each inlet accepts one of the four closed-cell energies without copying which owner has the stock. The uniform ground reading is retained as a control. The three excited energies are $(85-\ell)/2$ for adjacency levels $\ell=\sqrt5,-1,-\sqrt5$. These three filters and their bright inlet modes differ from the earlier cyclic three-port preparations. This protocol supplies a coherent address, a shared pass/fail filter, a balanced field and timed contacts. The archive supplies the geometry, birth and corroborating charge tag. [Registered cell exchange](../../../../../../../experiments/joined_seam/replay.py) · [Earlier cyclic preparations](../../material_return/README.md)

## Work, current and custody

One unit of position is one booked gateway pitch. Multiplying each successive owner's amplitude by $e^{iq}$ applies the impulse. On calibration copies an odd-exchange read and a port read after a half exchange recover both signs and magnitudes of the phase from the charged dimer. A neutral dimer gives the common time unit through its first transfer curve $P(t)=\sin^2(t/2)$. Work is read by summing the local odd-exchange and load-contrast measurements. The signed current has a separate check from the change in the charge's position on opposite launches at two short, equal clock settings. A final timed release reads which owner receives the charge and whether its original frequency is retained. [Preparation, meter laws and controls](measure.py)

| Local band | Inverse curvature | Simultaneous 99% interval for signed current at π/2 | Zero-kick work above the common 40 | Original band after π/8 with zero kick |
| --- | ---: | ---: | ---: | ---: |
| $+\sqrt5$ | 21.708204 | 0.04424–0.04782 | 3.602567 | 39.50% |
| $-1$ | 9 | 0.10915–0.11273 | 6.477778 | 2.14% |
| $-\sqrt5$ | 8.291796 | 0.11896–0.12254 | 5.764100 | 13.12% |

The bands are ordered by increasing closed-cell energy. The zero-kick column uses the same open-guide generator as the flight. All three have zero initial mean current and positive energy variance. The common field term is 19/72 in the printed c4 units. The current intervals use 1,048,576 simulated signed counts per band with the face identifier as the seed and a four-band Hoeffding allowance. The archive has sharp records. The work, flight and frequency retention shown here are probabilities of the commissioned simulator experiment. [Complete signed counts and held readings](readings.json)

The exact slopes follow from the actual middle owner's two ports. Write $P_\ell$ for its frequency projector, $p=(P_\ell)_{10,10}$ and $b=(P_\ell)_{3,10}$. The three local preparations are $P_\ell|o\rangle/\sqrt p$ at inlets 8, 10 and 0. The two real input overlaps across the guide bonds are $p$ and $b$. The measured work and initial velocity obey

$$K(q)=D(1-\cos q),\qquad v(q)=D\sin q,\qquad D=(p+b)/3.$$

Switching the phase of the last arm by π exchanges the two rank-three curvatures. Retaining which-owner information removes the immediate signed response. The earlier cyclic trio has identical curvature 1/9 on this guide, and the uniform reference has curvature 1/18. Even allowing the reference into the triplet, the largest ratio between any two of these four inverse curvatures is 2.618034. Mario's balanced six-owner source provides an independent calibration precedent and a one-band control. [Source-born six-owner recoil](../../../../../openwave/row_02/electron_weighing/free_scale/README.md)

## Can the recoil fix a rest energy?

Grant a common momentum scale proportional to $q$ and allow each line its own rest energy and signal speed. Two work readings at π/6 and π/3 fix both constants of the proposed shell $(R+K)^2=R^2+c^2p^2$. At π/2 the fitted shell predicts **1.02618101607 $D$**. The work meter gives exactly **$D$** on every line. In units of $D^2$ the squared-shell residual is $(\sqrt3-1)/4>0$. This exclusion holds even when an independent speed is fitted to each line. The physical observations are packet work and mean current on a finite guide. Applying the mass shell to those means is the hypothesis under test. An independent calibration of mechanical momentum, persistence of the same frequency through release and a freely stationary branch would be required to identify a lepton rest mass from this protocol. [Finite held-impulse theorem](Recoil.lean) · [OPH recoil premise](../../../../../openwave/row_02/RecoilReadout.lean)

From the research repository root, with the Collider checkout alongside it:

```sh
pkg=model.candidate_laws.reciprocal_seam.particles.standard_model.charged_lepton_comparison
python3 -B -m "$pkg.three_measurements.recoil.measure" ../large-defect-collider --verify
recoil=model/candidate_laws/reciprocal_seam/particles/standard_model/charged_lepton_comparison/three_measurements/recoil
proof="$PWD/$recoil/Recoil.lean"
(cd ../everything-settles/lean && lake env lean "$proof")
```

# Weighing a colour excitation from quiet seam records

At Level 13 source 1002002, the entropy and frequencies of retained comparisons recover two independently measured internal energies of the same three occupied ports. A separate one-bond instrument fixes the inverse temperature. Changing the comparison rate threefold preserves both inferred energies. Holding the number of comparisons fixed produces a conflicting result that the detector readily resolves. [Executable](entropy_thermometer.py) · [Issued, retained and rejected records](entropy-thermometer.json) · [Triangle and independent seam measurements](colour-binding.json)

| Source protocol | Inverse temperature from one bond | Two-octet gap from records | Singlet gap from records |
|---|---:|---:|---:|
| Poisson mean 2 | 0.49949 | 1.50445 [1.48505, 1.52400] | 2.98926 [2.92053, 3.05889] |
| Poisson mean 4 | 0.99916 | 1.50328 [1.48951, 1.51713] | 2.98338 [2.91708, 3.05100] |
| Poisson mean 6 | 1.50092 | 1.49607 [1.48357, 1.50864] | 2.99831 [2.91112, 3.08879] |
| Exactly 4 comparisons | 1.15213 | 1.63115 [1.61709, 1.64529] | 4.90140 [4.70923, 5.10635] |
| Independent seam energy readings | | **1.50101** | **3.00552** |

Energies are exchange-generator units relative to the symmetric three-colour sector. Brackets give at least 99% simultaneous coverage across the displayed entropy estimates under the registered independent simulations. Each source run issued 2,097,152 preparations. At mean four, 775,989 symmetric, 276,476 mixed and 3,938 antisymmetric preparations survived. All successes and first failing bonds are recorded. [Count model and intervals](entropy-thermometer.json)

## How the reference is prepared

Place three independently uniform colours at ports 0, 5 and 11. Hold their spatial positions throughout preparation. At each appointment, book one of the three internal seams uniformly with overall probability $\eta=0.75$ and leave the remaining appointments idle. A booked seam measures the antisymmetric projector $P_e=(I-S_e)/2$, where $S_e$ exchanges the colours at its ends. Keep the trial if every booked comparison is quiet. On a retained stock, measure its total colour sector. The starting distribution is maximally mixed across the 27 internal states. Central colour analysis commutes with every booked comparison, so the simulator samples its sector at preparation and discloses it after the filter. The initial sector probabilities are the dimensions 10, 16 and 1 divided by 27.

The simulated comparison history uses the exact sequential measurement probabilities. A symmetric state passes every comparison, and an antisymmetric state rejects its first booking. In the two-octet sector the first booking is quiet with probability one half. After a quiet result, a repeated comparison on that same seam is quiet with certainty, while a different seam gives quiet with probability one quarter. The script derives these transition rules independently with the full 27-dimensional swap matrices. No temperature or measured energy is used to generate these clicks. [Detector and pointer implementation](entropy_thermometer.py)

With $h=\sum_e P_e$, the unnormalized quiet map sends a central preparation $\rho$ to $(I-\eta h/3)\rho$. Marginalizing the unnormalized survivors over the **issued** Poisson appointment counts, with mean $\lambda$, therefore prepares a normalized reference proportional to $\exp(-\lambda\eta h/3)$. The same rule at a fixed count $M$ instead produces the weight $(I-\eta h/3)^M$. The held colour face has $h=3-C_2/2$. Its symmetric decuplet, two octets together and singlet carry internal energies 0, 1.5 and 3. [Colour-sector and binding measurements](COLOUR_BINDING.md)

## How a second observer infers the energy

A separate set of preparations places a known symmetric or antisymmetric pair on a single active bond and uses two idle booking slots. The calibrated difference between these eigenvalues of $P_e$ is one. The negative log of the ratio of retained antisymmetric to symmetric frequencies gives the inverse temperature $\beta$. This uses no triangle populations or fits to the triangle energies.

For a target uniform on sector $i$ of dimension $g_i$, the entropy is $S_i=\log g_i$. If the face's retained reference assigns probability $p_i$ to that entire sector, its relative entropy from the reference is $D_i=-\log p_i$. For any two such preparations the finite Gibbs identity then gives

$$E_i-E_j=\frac{(S_i-S_j)+(D_i-D_j)}{\beta}
         =\frac{1}{\beta}\log\frac{p_j/g_j}{p_i/g_i}.$$

Entropy alone has the opposite sign for the singlet compared with the symmetric sector. Its rarity against the measured common reference supplies the positive energy. At mean four the two contributions are −2.30259 and +5.28347 nats, giving 2.98338 units. [Finite cap identity](../../../../Lean/Thermodynamics/CapFirstLaw.lean#L56) · [Finite Gibbs energy identity](../../../../Lean/Thermodynamics/GibbsReferenceEnergyIdentification.lean#L257)

The independent octet comparator fixes the first pair in the antisymmetric red–green combination and the third colour to red. Its three seam comparisons returned 262,144, 65,596 and 65,742 antisymmetric clicks in 262,144 shots each. The independent singlet comparison uses the earlier three-colour face against the all-red preparation on exactly these ports. Their full seam readings were 79.50116 and 76.49564. The spatial preparation, fixed occupancy and common external contribution permit both differences to be measured on the same face. [Direct octet reading](entropy-thermometer.json) · [Direct singlet and symmetric energy readings](colour-binding.json)

This supplies an independently calibrated, faithful comparison reference on the internal colour algebra of three occupied sites. It is a commissioned, heralded preparation. All three sectors share a 76.5-unit boundary expectation in the localized preparation. This entropy experiment measures the internal exchange gaps. Weighing an absolute free-particle mass by the same approach requires including the vacant and populated sectors in a calibrated common reference and establishing the released excitation's rest frame. [One-stock filling ambiguity](../openwave/row_02/ENTROPY_MASS.md) · [Released colour energy distribution](COLOUR_RELEASE.md)

From the RER root:

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.entropy_thermometer --verify
~~~

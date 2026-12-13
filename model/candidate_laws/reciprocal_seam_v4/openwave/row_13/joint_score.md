# What if the two kinds of split can interfere?

**Then no phase score through twenty sweeps separates the compact and split families uniformly in mean.** The [revised score](split_phase.md#a-revised-comparison) works when a record distinguishes the two kinds of preparation. Here the experiment deliberately preserves interference between them. There are ensembles of coherent split inputs and of compact inputs that agree on *every* phase comparison in the [twenty-sweep class](../row_15/phase_price.md#which-receivers-are-covered).

[Cross ports](joint_score.json) · [Calculation and integer certificate](joint_score.py) · [Controls](test_joint_score.py)

## The extra comparison

Use the same Level 202 holders 1557806156 through 1557806862 and simulated follow-up as [the count-20 flag](split_phase.md). The receipt identifies the manifest and both earlier port banks. Keep both vacancies and the companion mobile, zero exterior and parked faces. Each free sweep U takes four matched continuing counts including waits. Use fresh copies. Write C for the six original compact columns, D for the sixteen minimum-price central splits and X for the six **unnormalized** successful outputs of the higher-cost split test at count 20. The two split families are orthogonal at preparation because their squared cut sums differ. Within X the metric is B = X†X.

Coherently control the preparation. One arm prepares Dᵢ and always writes success. The other prepares the launch for Xₖ and writes the result of its binary test. On success retain no record of the route except the interferometer arm. Hold one arm, freely delay the other by j sweeps and recombine. Multiply the X arm by z = 1 or −i in **both** protocols. Count success and plus together per initial attempt. With equal incident weights the probability is

    (1 + Bₖₖ + 2 Re(z tᵢₖ))/4.

Delaying X gives t = D†UʲX. Delaying D gives t = (UʲD)†X. The second bank is computed by applying the adjoint to the six X columns in reverse order, which requires transposing each oriented exchange and reversing the order of phase and gate. Both laboratory delays run forward. The [test](test_joint_score.py) checks the transpose against a separate bilinear comparison. The replay also checks both directions against the higher-family return bank.

A coherent preparation, common success flag, locked phases, bypass and readout are supplied. These comparisons are predictions on the registered path. The experiment does not grant interference between alternatives already distinguished in an observer's record.

## What changes

For the [fixed revised weights](test_split_phase.py), the nominal ranges over each separate split space stay below .00150. Allowing their coherent sum gives approximately [−.00317419, .00262830] by the generalized eigenvalues in the prepared metric. The compact column P B scores about .002209. This is a direct control for the effect of keeping both cross terms.

Could different weights recover the ordering? For each of the forty Hermitian quadratures A write Y = [D, 4X] and form

    diag(C†AC, −Y†AY).

The factor four changes coordinates for numerical conditioning only. The upper-right block **inside** Y†AY is four times the half-sum of the two cross matrices for the real quadrature, and four times their difference divided by 2i for the imaginary one. Append the identity comparison diag(I, −Y†Y). Let F send a Hermitian matrix W to its 41 real trace pairings with these matrices.

A positive definite W in the kernel gives two ensembles. Push its first and second diagonal blocks forward by C and Y respectively. The final equation gives their equal positive trace. Divide by it. Every complex return through twenty sweeps agrees. Therefore every trigonometric phase effect through this degree agrees, even on independent repeated draws from those ensembles. A uniform strict gap for a single mean on all pure inputs would extend to mixtures and is impossible. This does not establish a pair of pure inputs with all moments equal. It leaves longer delays, other readouts and identification on restricted preparations open. No binding energy follows.

## Precision of the obstruction

The [integer checks](joint_score.py) use the [short-horizon method](phase_witness.md#certifying-the-two-directions). A floating search proposes W rounded to billionths. Fraction-free leading minors and squared norms verify a smallest row singular value of F above .021, W above .0095 I, residual ‖FW‖ below 10⁻⁶ and Frobenius norms of W, its C block and its D block below 13, 7 and 3.

Allow absolute errors including rounding of 10⁻⁷ per original phase port and 10⁻⁹ per higher or cross probability. The following bounds on the changes in F use Frobenius norms across the whole stack.

* In C and D the changes cost less than 8 and 21 millionths. Each complex return entry costs at most 2√2 × 10⁻⁷. The squared Frobenius norms of its two Hermitian parts sum to that of the return matrix squared, so a d-dimensional block costs at most √20 d times the entry error.
* All remaining changes together cost less than 5.8 millionths. In billionths the higher tomography costs at most 3 per complex entry, hence 9 after doubling the joint rate and subtracting the flag. Each cross entry costs at most 4 since each real component costs at most (4+1)/2. Including the factors in Y, the squared bound in billionths is 40(36 × 144² + 192 × 16²) + 36 × 48², including the metric.

Thus the full change costs less than 35 millionths. For each compatible calibration, project W to the true kernel. Its Frobenius change is below

    (1 + 7×8 + 3×21 + 13×5.8) / (21000 − 35) < .0095.

Positivity survives. The matching ensembles may depend on calibration. These precision assumptions concern the simulated rates. They include no guarantee that the requisite coherent control is naturally available.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.joint_score"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_joint_score"
~~~

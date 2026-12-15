# One preparation for two ordered triples at both stops

**The two central triples can have the required ordered entropy weights on every undisturbed visit.** The construction repeats after two visits. This is an existence proof with a supplied mixture. It does not prove that repair selects that mixture from typical launches.

[End comparison, observers and instruments](exterior_balance.md) · [Mode certificate](ordered_reference.py) · [Calculation](exterior_balance.py) · [Full marginal checks](test_exterior_balance.py) · [Wall test](order_limit.md) · [Five individual turns](contact_angles.md)

## Which probabilities must agree?

Use [the same Level 4 release](six_radii.md) and its fixed exterior, with B next. Label the triple 291–290–481 by 123. Use the reflected order 483–481–290 for the other triple. With P, T, C, D and q as in the [measurement](exterior_balance.md), the target on each triple is the complete normalized list of exp(−βq), including all coherences in the colour basis. This is stronger than imposing the mean. Choose β=2 ln(2)/3. Measure each of the three pair odds, the difference D between the ordered and order-averaged local score, and the alternating probability. The last uses the [three-colour comparison](pair_triple.md).

Write k=√3/2, w=exp(−3β/2) and Z=10+16 w cosh(kβ)+w². The five required expectations in order are

    p, p, p, d, a
    p = (8 w cosh(kβ)+w²)/Z,    d = −16 k w sinh(kβ)/Z,    a = w²/Z.

These are .242052563, −.150651307 and .013228074 respectively. They follow from the four eigenspaces of q. The three pair means coincide since the real symmetric part of the reference is constant on each permutation sector. The imaginary part does not contribute to a sign mean. For a triple invariant under all common colour rotations these five numbers and normalization determine the full comparison matrix. Indeed, the commutant is spanned by the six permutations. The three P's give the transpositions, D gives the difference of the three-cycles up to an imaginary factor, and the alternating projector supplies their sum. They are independent already on permutations of the word 123.

## A positive solution on the actual guide

At B start with any mode in the table, selected by the weight in its last column. The words here use indices 0,1,2 for the three colours, with **no vacancy**. Take the span of the distinct arrangements of the stated word. For each contact use the ordinary T. Let F=AB be B followed by A, after dropping the common electric phase. Select the one-dimensional mode of

    L = (F+F†)/2 − i(F−F†)

at the root isolated near the indicated centre. On the last line mix all 729 words with equal probability. Apply the common rotation below and leave the preparation labels unread.

| Word | Dimension | Centre | Probability, rounded |
|---|---:|---:|---:|
| 000001 | 6 | 1.00000 | .092219617 |
| 000001 | 6 | −1.46825 | .171297383 |
| 000012 | 30 | 2.23602 | .043971472 |
| 000012 | 30 | −.17431 | .430371180 |
| 000012 | 30 | −1.27596 | .227556789 |
| Uniform | 729 | | .034583559 |

**Certificate.** Use the simple root enclosed by the bisection in [ordered_reference.py](ordered_reference.py), starting within .00001 of the listed centre, with 1 checked directly. For the characteristic polynomial f of L and root λ, evaluate the polynomial [f(x)−f(λ)]/(x−λ) at L and divide by f′(λ). This projects onto the mode by the Hermitian spectral decomposition, including when unrelated roots repeat. The interval check isolates a simple root by opposite signs and a derivative enclosure excluding zero on the final bracket. The rational root uses the exact zero and nonzero derivative. Its incoming mode is the uniform superposition on the one-marker sector.

Take the five traced readings above on 123 for each projector and append a 1. The uniform column has entries (1/3,1/3,1/3,0,1/27,1). Set the six probabilities to the solution with right hand side (p,p,p,d,a,1). The 384-bit ball calculation encloses each probability to radius below 10⁻¹⁸ and proves all exceed .034. This proves positivity and uniqueness within these six components. The components were selected for feasibility. The uniform term bounds the smallest full-register eigenvalue below by .034/729, admitting small changes of either sign.

**Why the next stop also works.** F and reflection commute with L. Each preserves the selected simple eigenspace in its word support, so the projector repeats after one sweep and the reflected triple has the same readings. For a unit mode z with Fz=λz, symmetry of each layer matrix gives F A conjugate(z)=λ A conjugate(z). This vector lies in the same simple mode. Hence Bz is proportional to conjugate(z). This reverses D in a fixed triple order, exactly as exchanging active and idle links does. All other target comparisons are real. A common colour rotation commutes with both visits. Thus the unprobed mixture alternates between the required marginals indefinitely. The stored frequencies are checks on finite copies, not an inference of persistence by extrapolation.

## Finite rotation settings

Use the 31 weighted first rays V of the [three-moment preparation](joint_regions.md). In the two-dimensional orthogonal complement choose W uniformly among the two basis rays and four equal superpositions with relative phases 1,−1,i,−i. Use the remaining orthogonal ray for the last colour. This gives 186 common settings. A choice of column phases cancels on each fixed-count input.

Every matrix entry of a reduced triple before rotation pairs words with the same colour counts because the discarded letters agree. Permuting the bra slots therefore expresses its rotation as a product of at most three ray projectors V,W,I−V−W followed by a permutation. Conditional on V, the six choices of W give the uniform moments through degree three. In degree three the mixed phase terms vanish and the diagonal weights in the four normalized symmetric count directions are all 1/4. Lower moments follow by tracing. Averaging W leaves products of V and I−V of degree at most three with slot permutations. The 31 rays integrate those moments exactly, as the [moment calculation](joint_regions.md) and the full triple replay verify. This reproduces the common unitary average on these triples. The fourth moments need not agree, as the [four-holder test](joint_four.md) illustrates.

The preparation, detector menu and coefficient were supplied. Their internal compatibility is testable. The [end triples](order_limit.md) already fail the identical ordered prescription. A physical interpretation still has to relate the calibrated record comparison to measured geometry.

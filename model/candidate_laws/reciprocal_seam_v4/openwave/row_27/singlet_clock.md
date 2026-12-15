# A clock comparison inside the two-class register

**G can record an odd answer at GH on record 2. On record 3 G and H
can each record the singleton class, as they discover on later comparison.** This has probability
\(1/54\) at the reference. Pure modular transport of the same register
would forbid it for every conversion of modular parameter to elapsed
records. A second comparison at B on records 4 and 5 tests the same rule.

[Predictions](singlet_clock.json) · [Calculation](singlet_clock.py) ·
[Exact replay on three colours](test_singlet_clock.py)

## 2a · Two histories on fresh copies

Use the [nine-holder preparation](../row_26/nested_screen.md) and the
[two-class register](../row_26/class_screen.md) on the same registered
Level 202 guide, release `20261203-electric-seams-v1`, run `level202-r3000`,
manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. Keep the registered contacts, equal charges
and fixed exterior. Supply the preparation, aligned class axis and sharp
odd test preserving coherence inside either answer. Count continuing local
records including waits from the release just before DG. Use no pulse here.

1. **Waiting for odd.** Use the [successive price readings](../row_26/price_noise.md)
   at GH then GI, or BF then AB. Each bit has odd probability \(1/3\).
   The switch probability \(w\) splits equally between 01 and 10. Thus
   the first odd arrives at delay 0 with probability \(1/3\) and at delay
   1 with probability \(w/2\). Score neither by the censoring value 2.
   The capped mean is \(4/3-w/2\) records. The third value represents
   a deadline, with no assertion of an arrival there.
2. **Repeat the first pair.** Keep the first odd reading. Let the
   second turn proceed unmeasured. At its end the two **original**
   holders each record their class flag. Compare them later, since H waits
   during GI and F waits during AB. Count the joint event that the first bit was odd
   and both now report the singleton, keeping every trial. If all three
   colour names are available on separate diagnostic copies, also count
   odd followed by any equal names.

| High minus low, \(t=+1/8\) versus \(-1/8\) | Capped wait | Odd then equal | Odd then both singleton |
|---|---:|---:|---:|
| G, records 2–3 | −449/150528 | +449/602112 | +449/1806336 |
| B, records 4–5 | −701/150528 | +701/602112 | +701/1806336 |

Absolute errors below \(10^{-4}\) per joint singleton frequency resolve
both changes. This is a precision requirement. Neither arm is postselected.
Independently, the [full phase flip](singlet_tag.md) on fresh copies
predicts \(\Delta r=-3\Delta w/10\) for the remote pass at I3 or A5.
Thus \(\Delta Z_{\rm class}=-\ln(3)\Delta r\) for the class edge term.

## Why the two readings differ

Order the triple H,G,I or F,B,A. Write \(X=S_{12}\), \(Y=S_{23}\) for swaps,
\(P=(I-X)/2\), \(Q=(I-Y)/2\). The swap means are all \(1/3\) and the
cycle mean is real. Together with rotation invariance these facts make
the marginal scalar on each permutation sector. Indeed the three swaps
and both cycles each agree within their conjugacy class, and the six
permutations span the invariant operators. The marginal commutes with
both contacts. Ignoring the first answer thus leaves the local marginal
unchanged. This justifies the second bit's marginal in the waiting test.

On the repeat, the first turn commutes with \(P\). Only the swap term
of \((I+iY)/\sqrt2\) can carry a first parity into its opposite. The
effect of a change of the **same** parity is
\[
 \tfrac12(P-YPY)^2=\tfrac12(P-Q)^2.
\]
Both squares before the factor are the same cycle comparison on three
sites. The total flip probability is \(w/2\), split equally between the
two directions since the marginal is unchanged. Conditional on the first
answer, rotation symmetry still holds. Of the final even component,
three of six dimensions carry equal names and one carries two singletons.
Hence the joint probabilities are \(w/8\) and \(w/24\).

## Which modular gaps actually change?

Write \(x=w-4/9\). Dividing the three sector probabilities by their total
dimensions gives the per-colour eigenvalues
\[
 \lambda_{10}=1/27-x/15,\quad
 \lambda_8=1/27+x/12,\quad
 \lambda_1=1/27-2x/3 .
\]
The permutation comparisons alone commute with this marginal. The
class register also contains the first site's singleton projector C.
Its squared Hilbert–Schmidt matrix elements between sectors,
\(\|\Pi_{10}C\Pi_{8}\|^2\) and \(\|\Pi_1 C\Pi_8\|^2\), are
\(10/9\) and \(2/9\) respectively, summing over both octets.
Within a class block the unobserved spin dimension multiplies each
logical eigenvalue by the same factor, cancelling in their ratios.
Thus the two signed differences of negative logs have slopes
\[
 \left.\frac{d}{dw}\right|_{4/9}
 (\log(\lambda_8/\lambda_{10}),\log(\lambda_8/\lambda_1))
 =(81/20,81/4).
\]
The ratio five pertains to first derivatives. The gaps are inferred from
the records under this specified algebra.

**2b · Scope.** The modular generator still commutes with P on every arm.
Evolution solely by this flow, with a fixed identification of the first
pair and a repeatable sharp first bit, cannot carry an odd pair into
two singleton answers. The test excludes that identification even at
zero drive. A moving identification, additional interactions or an
instrument disturbing the parity require separate tests. The change
of waiting probabilities does not establish clock dilation or a change
of earliest possible arrival. In fact the prepared family is strictly
positive on the same singlet support. Any fixed finite history has a
positive semidefinite effect, so its probability is zero on one arm only if zero on
every arm. Signed differences from blanks need not obey that restriction.
No proper interval or gravitational strength follows here.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.singlet_clock`
from the repository root.

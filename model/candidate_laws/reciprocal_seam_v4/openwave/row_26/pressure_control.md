# Same steady score labels, different pressure

**The two score histograms taken on separate copies cannot fix the pressure on 290–481.** Two preparations have identical individual score probabilities at every ordinary visit. They even agree on the zero flags after arbitrary permutations of all six colours. The [controlled overlap comparison](overlap_pressure.md) separates them.

[Integer check](test_pressure_control.py) · [Survey reference](survey_kernel.md) · [Which comparisons share a modular flow?](score_algebra.md)

## 2a · The comparison and its resolution

Use the occupied Level 4 guide 288–291–290–481–483–480 numbered 0…5.
Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
Keep the exterior fixed. B serves 01,23,45 and A serves 12,34. Holders count
one continuing record per visit, including waits. The two preparations below
are supplied variations of the survey reference with B next. Use fresh copies
for each question. Take the plus arm minus the minus arm.

* The 27 ordered score probabilities on 123 or 432 each change by **zero**
  before B and before A, even after permuting slots 1 through 4 just before
  reading. The zero-score probability alone agrees after any permutation
  of all six slots. These claims concern a single terminal read per copy.
* The odd rate p₂₃ increases by **.0000024**. The [active momentum current](pair_pressure.md)
  −2p₂₃ decreases by .0000048. As a direct check, 290 and 481 use the same
  colour basis and compare their letters. Matching falls by .0000012.
* On separate copies use the pooled rotations of 123 followed by the
  zero flag on 432. Its probability 5(1−p₂₃)/9 falls by 1/750000.
  Alternatively, measure only holder 483 in an arbitrary orthonormal
  colour basis, ignore that result and then ask the 432 zero question.
  The probability falls by **.000001**. The test checks the latter
  intervention directly by deleting terms between different letters of
  483. A common colour rotation leaves both preparations invariant, so
  this comparison needs no alignment of that local basis with the others.

With exact preparations and interventions, absolute errors below .0000005
per reported probability preserve the signs of all three binary contrasts.
These are calculated probability differences. No finite sample size is
assumed.

## 1 · A stationary variation on the existing guide

Use the common rotation average in the survey preparation ρ. For each
three-slot subset take the product of the two unnormalized alternating
colour tensors on that subset and its complement. The entries of each
tensor are permutation signs on the six arrangements of 123 and zero
elsewhere. The 20 products have support on 90 words with two copies of
each colour. Their outer products sum to G. Directly, G² = 144 G and
tr G = 720. The projection H = G/144 commutes with every swap. Each
product acquires only the common phase det(U)² under a global rotation U.

Remove the common electric phase. Write F = AB for B followed by A with
the native turns T = (I+i Swap)/(1+i). Set

    X = H [−6 I − 8(F+F†) − 17i(F−F†) + 4i(F²−F†²)],
    ρ± = ρ ± 5 × 10⁻⁸ X.

X is Hermitian, traceless and commutes with F. Both arms repeat after
a sweep. The norm of X is at most 64. The survey includes more than
.0025 of I/729, so both arms are strictly positive. The construction is
an existence test among periodic preparations. It allows changes of the
uniform component beyond a reweighting of the original four inputs.

The zero flag projects onto fully symmetric colours. Every three-slot
choice takes at least two slots from the same alternating tensor, so
the flag annihilates H. This persists through any sequence of swaps or
native turns. For the other labels, the integer test gives the following
traces with X before B and with BXB† before A.

| Comparison | Trace |
|---|---:|
| Each of P₂₃, P₁₂, P₁₃ respectively | 24, −26, 2 |
| Sum of pair odds on any triple within 1234 | 0 |
| Each three-cycle on the same triple | 0 |

These traces fix the changes of all four score frequencies by the
[triple identities](regional_labels.md). Each sector carries one
irreducible representation of the common colour rotations. Its diagonal
block of the variation is scalar, so zero sector trace gives zero change
even in each resolved label. This proof covers either ordering of the
triple. Full labels on triples involving an outer holder can change.

The test stores real and imaginary parts separately as integers. It
multiplies each turn by two and each projection H by 144. The denominator
for X is 144 × 32². Checking a further sweep on both sides adds 32².
Even the bound 20 × 64 × 4²⁰ × 6 × 90 for intermediate entries and trace sums
fits signed 64-bit arithmetic.

## 2b · What this decides

The independent pressure comparison distinguishes material readings
that steady score labels alone would identify. Neither the perturbation
size nor its pressure contrast sets an area coefficient or a proper time.
The controlled overlap test uses fresh copies with a changed measurement.
It does not require a joint sharp reading of the two overlapping scores.

Run from the repository root.

```sh
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_pressure_control.py
```

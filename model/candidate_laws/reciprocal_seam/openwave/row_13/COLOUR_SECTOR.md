# Row 13 · Which colour state lies lowest on the contrast and exchange generator

**The lowest level of every connected sector is colour-symmetric, and every colour singlet lies strictly above it.** The statement concerns the continuous generator that the binding records of this row commission beside the registered services of Reciprocal Seam:

$$H=\sum_{\text{seams}}\left[\kappa (n_a-n_b)^2+\frac{1}{2}(I-S)\right].$$

Here $n$ reads 1 at an occupied end of a seam and 0 at a vacancy, and $S$ exchanges the whole stocks at the two ends. [Binding bound](BINDING_BRIDGE.md) · [Uniform source](BINDING_PREPARATION.md) · [Receipt](colour-sector.json) · [Script](colour_sector.py)

## Statement and proof

Take any seam graph, any $\kappa$ and any inventory of stocks. Where the electric record is kept, an exchange also writes the transported charge on its seam. The three colour levels carry the same charge, so that record is the same for every colour.

1. In the basis of stock placements every off-diagonal entry of $H$ is $-1/2$ or 0. No term reads which colour a colour stock carries.
2. Let $\varphi$ be the lowest vector of the same inventory with every colour stock of one colour. Give each placement the amplitude that $\varphi$ assigns to its occupation, whatever its colours. On this copied vector an exchange of two unlike colours returns the same amplitude, so its term vanishes as it does for two like colours. Every other term acts as in the one-colour sector. The copied vector is an eigenvector at the one-colour level.
3. Its entries are positive. By the Perron–Frobenius theorem, a positive eigenvector of a connected symmetric matrix with non-positive off-diagonal entries belongs to the lowest level, and that level is simple.
4. The copied vector is unchanged by every exchange of the colours of two stocks. A colour singlet belongs to a different symmetry class of those exchanges; for three stocks it changes sign. It is therefore orthogonal to the lowest vector, and the lowest singlet level lies strictly above the lowest level.

The argument uses the common sign of the exchange amplitudes and the colour-blind diagonal. It holds at every $\kappa$ and with any further diagonal term.

## The closed cell

Six colour stocks, two of each colour, on one closed twelve-port cell at $\kappa=8$: 924 occupations times 90 colour words give 83,160 placements, and the seam exchanges connect all of them.

| Reading | Value |
| --- | --- |
| Lowest level, six stocks of one colour | 84.923841928 |
| Lowest level, two stocks of each colour | the same level; the copied vector is an eigenvector within $10^{-9}$ on all 83,160 placements |
| Lowest level of the colour-singlet sector (five singlet colour states) | 89.804556112 |
| Singlet level above the lowest level | 4.880714184 |

## The uniform source

Under the source rule and the breakup thresholds of the [occupation census](binding-occupations.json), stocks of one colour lie below the threshold in 5,985 of 83,160 charged classes and in 32,760 of 207,900 neutral classes. These are exactly the classes in which the singlet sources lie below it. Twice the mean of a singlet class is 17 times its occupied boundary plus its occupied internal seams, less its weak–weak seams, plus its nominated colour pairs. A one-colour class keeps the boundary term and the colour–weak seams alone, so its mean is never larger.

## What this decides

- **What holds.** On this generator the contrast term carries the binding below the breakup floors. It counts seams between an occupied and a vacant end and reads no colour.
- **Not yet shown.** Binding that depends on colour, and a singlet as the lowest state of three colours.
- **What would show it.** An exchange whose amplitude carries a sign for two identical stocks, the exchange sign of [row 07](../row_07/README.md), on the same occupations, with the singlet level compared against the one-colour level. A generator whose off-diagonal entries share one sign gives the ordering above on every graph.

## Replay

```sh
OPENBLAS_NUM_THREADS=1 python -B -m model.candidate_laws.reciprocal_seam.openwave.row_13.colour_sector --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_13/test_colour_sector.py
```

The first command takes about 45 seconds on one thread. The levels are floating-point eigenvalues of exact rational matrices and are compared within $10^{-7}$. The census numbers are exact counts, and the script first reproduces the singlet histogram of the occupation census.

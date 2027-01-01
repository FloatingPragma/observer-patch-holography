# When would A have to assign equal durations to its own ticks?

**Only A’s local clock enters the energy comparison.** On these four preparations the same 85 books admit both uniform intervals at A and a repeating ratio of 1, 1, 4. A minimal autonomous quantum predictor of A’s payer and intake position separates the proposals. In units of h per return duration, the least possible mean energy above ground is **5.5 for equal gaps and 9.5 for unequal gaps**. Measuring an upper bound below 9.5 for that predictor, with its duration and energy independently calibrated, would force equal spacing within this model. No such energy bound has been measured.

[Measured pair](README.md) · [Exact tests](spacing.py) · [Order constraints](../period_bounds/README.md) · [Uniform-step result without minimality](ENERGY.md)

With [extra memory](BOUND.md) the unequal minimum drops to 7.5 at sixteen dimensions. An upper bound of 9.5 alone would therefore be insufficient without the dimension assumption.

## 2a · What A distinguishes

Use the first 27 receipts of 65180 on the bounded 202 trains, masks 3, 6, 9 and 12, with and without the standing comparison. At each receipt record the payer slot and the number of consecutive receipts up to and including this one since the last issue. These are already in A's book. No future entry is needed. The word repeats after twelve credits in every retained window.

Starting at each credit i from 1 to 12, compare the four answers at i, i+3, i+6, i+9. **The twelve strings are all different.** The check covers 24 books from three orientations. At orientation 1 the payer alone gives only five strings. Keeping the position within the intake matters. The four preparations at each setting rotate a single word by multiples of three.

## 2b · What another reader can check

Fix the [four comparisons with C on](../period_bounds/README.md). A, B and C can all retain equal intervals on their own clocks under the specified order constraints. A can also use gaps in any permutation of (1,1,4) while B and C each advance uniformly by 2 in the same proposed units. Or all three can use that same unequal pattern. The [integer check](../period_bounds/check.py) constructs separate feasible dates in each case, with the same dates per reader across the four trials at A, B and C. Other readers can change their gaps.

These dates witness compatibility with matched payments and clock reports. They supply no universal clock or simultaneous start. The numbers can be rescaled together. Each reported forecast is about receipt numbers, and each energy below is relative to A’s own proposed interval.

## A conditional quantum reconstruction

Assume a closed predictor with a time-independent Hamiltonian, one fixed measurement and a preparation for each start. It predicts the two recorded labels with certainty when queried once on a fresh copy. There is no new input, measurement feedback or count supplied to the predictor. Allow three unknown positive durations a,b,c repeating on A, beginning at the first receipt. Let L=a+b+c and T=4L. The question is which durations are possible in the **smallest** Hilbert space that can make these forecasts. The physical law does not impose this dimension or even this kind of predictor.

1. **Twelve positions are necessary.** For any two starts among the first twelve, one of the four delays 0,L,2L,3L yields distinct certain answers. Their supports at that delay are orthogonal. Undo the same unitary on both. The twelve original supports are pairwise orthogonal.
2. **At dimension twelve the energy weights are fixed.** Each support is a line. Position 13 is orthogonal to positions 2 through 12 by the same argument, so it returns to the first line at T. Each energy eigenvector has constant overlap magnitude with the twelve time translates, which form a basis. Its squared overlap is therefore 1/12. An energy eigenspace of dimension greater than one would contain a vector orthogonal to the first position, which is impossible. All twelve energies relative to the lowest are distinct nonnegative integers in units h/T, by the return up to common phase.
3. **Four residues constrain each gap.** Overlaps at L, 2L and 3L vanish. Fourier inversion modulo four gives three energies in each residue r. Write them r+4n. For each gap g among a,b,c, overlaps at g+kL vanish for k=0,1,2,3, using the return cyclically. The same inversion now gives, within each residue,

       Σ exp(−2πi n g/L) = 0.

   Three unit complex numbers adding to zero are an equilateral triple. For every within-residue index difference m, the fraction m g/L modulo one is 1/3 or 2/3. If any two indices are adjacent, each of the three gaps is at least L/3 and all must be equal.
4. **Energy decides between the two minima.** With equal gaps, consecutive levels 0 through 11 are possible and cheapest. With unequal gaps each residue needs three indices at least 0,2,4 in sorted order. The mean is at least 3/2 + 4·2 = 9.5. The spectrum r+8j for r=0,…,3 and j=0,1,2 attains this for any permutation of (1,1,4)L/6.

## Which other three-gap proposals survive?

The same proof gives an exact test. Write the three fractions g/L over their least common denominator D. Irrational fractions fail the equilateral condition. D must be divisible by three and none of the numerators may be divisible by three. Indeed D divides 3m for each index difference, so each difference is a multiple of D/3. A numerator divisible by three would then give an integer phase. The smallest mean in units h/T is

    3/2 + 4D/3.

To attain it set M=D/3 and use the twelve energies r+4Mj with the indices above and equal amplitudes. For positions separated by one or more complete L intervals the sum over r vanishes within the cycle. Otherwise the sum over j vanishes, since the residual separation is a gap or its complement modulo L. This yields twelve orthogonal positions. Group their projectors by the measured answer to obtain one fixed readout. Shifting the initial state by multiples of L gives all four starts at a fixed setting. The [exact reader](spacing.py) tests the construction with rational arithmetic, including a forbidden 1,1,2 pattern and an allowed 1,4,4 pattern.

This construction supplies a quantum description. A classical twelve-position register also predicts the recorded labels. Even within dimension twelve the uniformly sampled mixture of all twelve sharp positions is I/12, whose modular flow fixes every reading. Reweighting those positions by positive probabilities leaves every position projector fixed under that mixture’s modular flow. The Hamiltonian used to predict the next answer therefore cannot be inferred by taking the logarithm of those recorded frequencies. A different reference state and access to a phase-sensitive operation would need independent justification.

Run `python -IBS spacing.py` and `python -IBS ../period_bounds/check.py`. The statements concern exact sharp outputs and exact periods. No rounding of an empirical duration to a rational fraction is justified.

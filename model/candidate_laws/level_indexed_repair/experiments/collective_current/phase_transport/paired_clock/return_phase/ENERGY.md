# How much energy would a quantum clock need to predict these receipts?

**The sharp lower bound is 11/2 in units of h per twelve-credit period.** Even the coarser four-mark predictor needs at least 3/2 in those units. These are tests of a proposed autonomous quantum description of the [return signal](README.md). The observer records establish distinguishability. Uniform elapsed intervals, a Hamiltonian and an independently measured energy remain premises. We have no rest-energy measurement here.

The [three-gap calculation](SPACING.md) relaxes equal spacing in the minimal predictor using a finer local reading.

## 2a · The question the clock must answer

On each credit, did an intake of all three payers end here? The next local entry confirms the answer. On bounded Level 202 the first 27 credits of A and B each follow a rotation of

    001001000000

repeated with period twelve. The [reader](energy.py) verifies this in all 24 prepared cases, including the two new orientations and both settings of C. Every lag from one to eleven separates two different certain answers. Reading only every third credit gives a rotation of 1100 with the same property at lags one to three.

Suppose a proposed clock evolves freely from its own preparation, uses one fixed readout and predicts the answer with certainty when queried on a fresh copy at any of the specified dates. No new payer, reset, feedback, credit number or other time input may help the predictor. Allow a different initial state for each train. Write δ for a proposed constant duration between samples on this observer's clock, d for 12 or 4, and T=dδ for the duration assigned to one output cycle. This is a local hypothesis. For the coarse and fine comparisons to refer to the same T, require three fine steps per coarse step.

For a time-independent Hamiltonian H bounded below by E₀, write U for its advance by δ. Distinct certain answers of a common effect have orthogonal supports. Pull a distinguishing pair at lag k back by the inverse evolution to the earlier date. The initial support and its translate by Uᵏ are orthogonal. Thus the first d translates are mutually orthogonal, allowing arbitrary additional dimensions, degeneracy and a mixed preparation. The same step occurs in [Mario's receipt bound](../../../../source_cone_geometry/arrivals/reciprocity/replies/pulses/echoes/CREDITS.md).

## 2a · From those witnesses to an energy bound

The result belongs to the family of [energy bounds for distinct states](https://arxiv.org/abs/2111.00297). Here is a finite proof that needs no return of the hidden quantum state. Put X=(E−E₀)δ/h in the prepared energy distribution, where h is Planck's constant. The preceding orthogonality gives

    E[exp(−2πikX)] = 0,     1 ≤ k < d.

Take a real trigonometric polynomial p of degree at most d−1, with period one, satisfying

    p(0)=0,    p(j/d)=j/d,    p′(j/d)=1    for 1 ≤ j < d.

It exists uniquely. The homogeneous problem has 2d−1 zeros counting multiplicity, more than the maximum 2d−2 for a nonzero polynomial in this space of dimension 2d−1. Multiplying by the (d−1)st power of the circle coordinate reduces the zero count to the ordinary polynomial bound.

Now g(x)=x−p(x) vanishes at 0,1/d,…,(d−1)/d. Its derivative has d−1 prescribed zeros and, by Rolle's theorem, one between each two successive nodes. These 2d−2 zeros exhaust the bound and are simple. The derivative has mean one, so it cannot vanish identically. On the final segment g rises to g(1)=1. The alternating derivative signs make every interior node a minimum. Thus g is nonnegative on [0,1], with equality only at the nodes. Periodicity of p extends the inequality to all x ≥ 0.

The mean of p(X) is its constant Fourier coefficient by the vanishing moments. Averaging p on the d equally spaced nodes gives the same coefficient. Therefore

    (mean E − E₀) T / h = d E[X] ≥ d E[p(X)] = (d−1)/2.

Within the predictor class, equality forces the occupied energies to be E₀+j h/T for j=0,…,d−1. The vanishing moments then give equal weights by finite Fourier inversion. The weights alone do not establish the readout. A coherent equal-amplitude superposition on this ladder realizes equality. Its successive positions are orthogonal Fourier states. A projector onto the positions carrying a one gives the measured word. Moving the starting position prepares the other rotations.

## What the clock still cannot weigh

Adding 12 h/T to level j=1 of the twelve-position clock leaves **every integer-step operation identical**, while raising the mean from 5.5 to 6.5 h/T. The [calculation](energy.py) gives respective probabilities 0.407608 and 0.353945 of returning to the starting Fourier position after half a credit. This is a proposed extra measurement, requiring an independently timed preparation and position analyser. Neither probability was read in the books. No postprocessing of these integer samples can select the lower ladder.

For OW-03, assigning a full output cycle to the period h/(mc²) and taking mc² as the entire available mean energy above ground would give one unit. Even the four-mark predictor excludes that joint assignment. The actual device exchanges payments. Its background, apparatus and source may carry energy, and an excitation's rest energy need not be the energy budget of the entire autonomous predictor. An independent phase reference could also time a relative phase without predicting every payer. The bound excludes one attempted identification on this preparation. Neither an electron nor an action scale follows from the four symbols.

Run `python -IBS energy.py` in this directory. The proof uses exact integer lag witnesses. The displayed half-step probabilities illustrate two supplied extensions.

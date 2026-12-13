# How much can a short vacancy-tie preparation achieve?

After release, two position readers compare their records of the occupied
seats at a common cut of the alternating visits. Ask whether the recorded
separation is at most eight seats more than half the time **in repeated
preparations at each cut**. The [pair comparison](../pair_band/projection.py)
bounds that probability on the infinite line, and hence before a finite
boundary can affect the comparison. Its integrated two-band weight \(p\)
is an intermediate calculation. The detector counts separations.

## Why seven visits

Start with a sharp pair at 0 and 1, with 0 even. An ordinary strict opening
can supply that occupied pair. Each ordered internal branch sees the same
vacancy dynamics, provided all exchanges are funded and no record copies
the path. Supply forward visits on bonds **1, 2, 2, 2, 1, 0, 3** in that
order. Bond \(j\) joins \(j,j+1\). There is no filtering or phase reference.
The ordering is a choice of preparation, separate from subsequent free visits.

[launch.py](launch.py) checks every schedule of at most seven visits on
seats 0 through 4, merging identical complex outputs at each depth. With
\(e\) the band weight at gaps of at least eight vacancies, the uniform
lower bound is
\[
\left[\sqrt{p-e}-\sqrt{e(1-p)/p}\right]_+^2.
\]
The code tests strict majority by squaring with sign checks. This selection
criterion is specific to that inequality and range, chosen in the course
of the search. It does not establish the minimum for other detectors.

* No shorter schedule passes. Three of 830 distinct seven-visit outputs
  pass. The selected one has the greatest \(p\) among those three, \(13/20\)
  versus \(129/200\) twice. Its \(e=8275151/625000000\) gives a lower
  bound above 0.5091. Commuting visits can change the representative
  schedule printed by the survey.
* Visits 1, 0, 2, 3, 1, 0, 1 give a larger \(p=2111/3200\), but their
  lower bound falls below 0.498. Failure to certify leaves the actual
  majority question open for that schedule.

## An upper limit independent of visit count

Allow any finite sequence of the same fully funded ties, their inverses
and full swaps, from any sharp pair on at most twelve contiguous seats.
Pad the interval by untouched vacancies to twelve. This limit applies to
the entire preparation support, including temporary excursions. Extra
load phases, measurements, missing exchange branches and external control
registers lie outside the proof.

In the binary pair basis let \(B\) be the 66 by 12 incidence matrix of
occupied seats, \(J\) the all-ones matrix, and
\[
P_0=J/66,\qquad P_1=(BB^*-22P_0)/10,\qquad P_2=I-P_0-P_1.
\]
These are orthogonal projectors since \(B^*B=10I+J\). They commute with
all seat permutations and hence with every tie
\(((1-i)I+(1+i)S_j)/2\), where \(S_j\) swaps two binary seats. Every
sharp start has weights \(1/66,1/6,9/11\) from their constant diagonals.
This symmetry concerns occupancy, independent of internal gauge labels.

For the compressed integrated band comparison \(P\), set
\(a=846/1000,\ b=714/1000,\ t=87/100+a/66+b/6\).
The two rational multipliers were chosen by numerical search for an upper
bound. [certificate.py](certificate.py) verifies **exactly**
\[
D-P>0,\qquad D=tI-aP_0-bP_1.
\]
Taking the expectation with those conserved weights gives **\(p<0.87\)**.
This is an upper bound on band weight, not a probability ceiling for the
range detector. The phase-assisted eight-seat packet exceeds the bound
and has amplitude sum zero, whereas every tie preserves the initial sum one.

To verify the matrix inequality, translate the interval by whole cells.
Each cell translation multiplies every ratio by the same unit phase on
\(X=it'\), with real \(t'\), which cancels in \(P\). The two origins 0
and 1 therefore cover both parities. For each origin, clear the common
denominator \(((X+1)(X+1-i))^q\), \(q=\max\lfloor y/2\rfloor\), from
the pair ratios. Let \(U\) contain the resulting polynomial coefficients
and \(H\) their monomial Gram matrix evaluated by exact residues. Thus
\(P=UHU^*\). Since \(D>0\), the two Schur complements of the block matrix
with diagonals \(D,H\) and upper block \(UH\) give the test
\(H>0,\ H-HU^*D^{-1}UH>0\). Both pass by positive leading principal
minors in Gaussian rationals.

From the repository root run

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.pair_cap.launch
python -m model.candidate_laws.reciprocal_seam_v4.research.pair_cap.certificate
python -m pytest -q model/candidate_laws/reciprocal_seam_v4/research/pair_cap
```

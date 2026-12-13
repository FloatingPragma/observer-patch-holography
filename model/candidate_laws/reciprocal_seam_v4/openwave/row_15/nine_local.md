# Can the holders read the duration price without a sweep reference?

**Yes for the two prepared singlet lines.** Local charge counts, one same-colour coincidence test and a phase pulse on fresh copies recover the entire four-count price. The electric squares alone give the opposite ordering. A second method replaces the pulse by a changed exterior on separately prepared trials.

[Counts](nine_local.json) · [Calculation](nine_local.py) · [Tests](test_nine_local.py) · [End clock](nine_meter.md) · [Direct signs on the full ten](nine_native.md)

| Prepared line | Electric squares | Exchange of two positives | Exchange of unlike charges | Total per four counts |
|---|---:|---:|---:|---:|
| N | .80956025 | 1.21708145 | 1.12653786 | 3.15317956 |
| P | .99136578 | 1.12059911 | .85151048 | 2.96347536 |

The totals agree with the independently calculated exchange-sign comparison within 10⁻⁹ in numerical replay. The method needs neither a bypass nor a projector onto a selected mode. It assumes the [calibrated local gate](../../SPEC.md#the-local-comparison), a common colour frame and the supplied singlet preparations.

## Three sets of terminal reports

Use the [same two launches](nine_meter.md#the-two-preparations) on 1557806147 through 1557806862. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the path and priorities. These are simulated follow-ups. Exchange 8 stays parked. At each offset A, B, C, D use independent copies from the same source. Include waits on each participant's aligned record clock.

1. Stop **before** the chosen visit. Record all nine cut squares in thirds squared. On each active bond k record the two charges in thirds, the cut immediately to its left (zero at the boundary), and whether two positives have the same colour in the agreed frame.
2. Stop **after** that visit. Read the two charges and the left cut again.
3. On another copy apply the local phase exp(iπq/5) for charge q in thirds to each active left endpoint immediately before that visit. Take the same final reports as in 2. This is a supplied intervention. The later offsets always use a fresh undisturbed history up to their own comparison.

As an alternative to 3 supply copies of the **pre-visit** preparation with the same amplitudes and all electric writings shifted by −1 from their preparation, including the [compensated exterior](nine_meter.md#change-the-exterior). Give them just the selected matching with this fixed boundary. This requires the ability to prepare each offset separately and to choose that first matching. Subtract the known background from the recorded left cut when matching bins. Following the shifted trajectory for several visits would generally give the wrong input. No trial changes its exterior in flight.

## Recover the unlike-charge term

Group readings by left cut f and unordered charges a < b. The four columns of interest are the input frequencies A,B for orders ab,ba and the two final frequencies of ab. All frequencies are per launch. No division by the population of a rare bin is needed. Sum over spectators, retaining the same colour and all matching writes in each comparison. Other active bonds preserve f and the charge pair. Their unobserved unitaries cancel from these probabilities since the matching is disjoint and each exchange changes only its own cut.

Let r denote the sum of conjugate(ab amplitude) times ba amplitude over paired alternatives. The odd probability in this bin is (A+B)/2 − Re r. For a known background shift u and a pulse angle α put

    d = [(f+u+a)² − (f+u+b)²]/216,
    g = π/4,   w = √(g²+d²),   t = sin(w)/w,
    c = (−d t + i cos w) g t exp[iα(b−a)].

The ab output frequency is

    (1−g²t²) A + g²t² B + 2 Re(c r).

Indeed the first row of the two-order rotation, up to a scalar and before including the pulse, is (cos w − i d t, i g t). Two such probabilities recover both components of r. The pulse rotates c by π(b−a)/5, whose sine never vanishes for the three distinct charge differences 1, 3 and 4. The alternative u = −1 changes d. The tests check the entire reconstructed odd projector on **every** allowed two-order block by independent exponentiation, for each method. This proves the inversion on any coherent input in those blocks, including mixtures.

## What the charge records miss

Two uppers or two lowers have zero odd probability. For two positives the odd contribution is

    Pr(both positive) − 2 Pr(both positive and same colour).

In the six-positive singlet, let W have the ten unnormalized products of two alternating triples as columns on the 90 colour orders. Let S exchange the two adjacent positive ranks and C select equal colours. The integer check gives Wᵀ(I+S)W = 4 Wᵀ C W for all five possible adjacent ranks. The columns span the five-dimensional sector. This identity implies the displayed formula separately at every layout and hence also on their mixture. The colour reading is a distinct calibration. Applying the formula to a general nonsinglet is unjustified.

**Blind control.** At A take the fixed layout U L C C C L C C C U, where C denotes a positive. Both active contacts compare two positives. One singlet gives odd on both by alternating the first and last three positives separately. Projecting the singlet span onto both even signs gives a nonzero alternative. Every charge and electric reading of this visit agrees for the two inputs with either pulse or boundary, yet their visit prices differ by π. The same-colour test distinguishes them. This excludes an inference from those charge readings alone on the general singlet at one visit.

## Precision

Add all odd probabilities times π/2 and all pre-visit cut squares divided by 108. In the receipt, divide integers by 10¹². Each bond gives the keys (f,a,b) and two columns N and P. The five entries per key are A,B and the ordinary, pulsed and shifted ab frequencies. The colour entries are the two unconditional frequencies in the displayed subtraction.

With exact settings and absolute error ε on each frequency and mean square, the sum of absolute reconstruction weights bounds the price error by 600ε using the pulse, or 14,224ε using the shifted preparation. Both distinguish the prices at ε = 10⁻⁶. These are conditional sensitivities.

For a sampling bound with the pulse, score each whole copy by its applicable weights and sum over that copy's simultaneous bonds. At the input include the electric sum, bounded by 9 × 36/108 since the total positive charge in thirds is six. On two positives use +1 or −1 for different or identical colours before multiplying by π/2. The other scores follow the four linear weights per key. Summing the squared score ranges over the twelve settings of one launch gives less than 884, allowing arbitrary correlations within a copy. With n independent copies per setting of **each** launch, Hoeffding's bound for an error of .18 or more on the difference is 2 exp(−n × .18²/884). At n = 150,000 that is below .01, enough to distinguish the ordering at the predicted difference .189704. This is a forecast of required sampling under ideal calibration.

The test reads the sum of the four visit means. Its interpretation as the stationary duration price uses the verified repeating preparations. The observed ordering differs from the [relative sweep phase](nine_meter.md#one-terminal-reading). Neither reading fixes the absolute energy of either nine in isolation.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.nine_local"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_nine_local"
~~~

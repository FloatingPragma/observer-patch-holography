# Can the holders remove the companion’s price?

**Yes for one relative excitation measurement.** Against a reference made from each launch itself, spreading the three weak members costs exactly **1/54 radian more** for the neutral nine than for the positive nine in the first active generator. Neither the companion cut nor an arbitrary constant per stock contributes. After one sweep the order can reverse even when the companion never moves and its field cost cancels exactly.

[Predicted readings](exchange_ref.json) · [Calculation](exchange_ref.py) · [Local transfer checks](test_exchange_ref.py) · [One-count interference](../local_energy/SCALE.md#one-phase-for-the-complete-ten-with-an-exact-companion-subtraction) · [Clock and work](../row_13/cycle_work.md)

## A reference with the same labels

Use the [signed ten](../row_13/escape.md#one-launch-and-one-release) on holders 1557806156 through 1557806862. The Level 202 wiring and priorities come from release `20261203-electric-seams-v1`, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are supplied simulated releases with zero exterior, retained writes and parked faces.

On seats 1…9, each triple has two colours of charge +1 and one weak member W, upper of charge 0 or lower of charge −3, in thirds of e. The neutral nine N has one upper, the positive nine P has one lower. Label the minority position A, B or C by its triple. The companion on seat 10 carries the compensating label, and 0 and 11 start vacant. The signed preparation uses all 27 placements with alternating amplitudes and the same antisymmetric colour pairs throughout.

On reference copies ask the single question whether seats 2, 5 and 8 all carry W. This selects the centre of each triple, with probability 1/27 for any minority input. Preserve alternatives within the answer. As a control ask whether **none** of these seats carry W, with probability 8/27. The analysis uses these normalized preparations. Rejection and the cost of preparing them are separate from the subsequent measurement. Match each reference to its source, including minority amplitudes.

Start the holders’ clocks on release. Count continuing records including waits. Use the original four matchings by left endpoint

    (8,4,0), (9,3,7,1), (6,10,2), (5).

In the parked control omit exchanges 0, 9 and 10 throughout. Retain all electric terms and counts. This confines all nine labels to their interval and fixes the companion cut at 0 on N or 3 on P.

## The measured gain

On fresh copies at a chosen stop read all eleven cuts F in thirds. Accept with probability ΣF²/244. On other copies choose a link uniformly from the matching of interest and read the odd sign of full exchange including its write. For the two frequencies p, o and m active links, use the [calibrated contact scale](../local_energy/SCALE.md)

    H = (244/108)p + (π/2) m o,
    gain = H(spread) − H(centre),       contrast = gain(N) − gain(P).

The units are radians per continuing count. Include every released attempt. No return is required. The comparison uses mean active prices on distinct preparations. It does not measure how much work the preparation apparatus expended.

Let f be the incoming field of a triple with weak charge w. The two internal cut squares sum to

    left    (f+w)² + (f+w+1)²
    centre  (f+1)² + (f+1+w)²
    right   (f+1)² + (f+2)².

Choosing either end with probability b each gives excess 2b(1−w) over the centre for **any** f. Thus the centre uniquely minimizes this electric mean among reflection-symmetric placements at fixed charges. No claim of a minimum for arbitrary asymmetric preparations or the whole generator is needed.

With b = 1/3 the three triples give 6 on N and 4 on P. The boundaries and the companion cut agree in each subtraction. The exchanges on links 4 and 8 are odd with certainty on the signed input. Swapping colour with W reverses the placement sign, and swapping the two colours reverses the pair sign. On the centre branch both odd probabilities are 1/2 because the exchange takes it to an orthogonal order. Link 0 also gives 1/2 on both branches when active. These tests cannot mix different minority positions at launch. Thus for arbitrary coherent inputs or mixtures **independently** within either class,

    gain(N) = π/2 + 1/18,       gain(P) = π/2 + 1/27.

The first visit preserves its own generator, so the same result follows after one count. The end-only control instead gives contrast −1/108 against that reference. Its two internal odd probabilities are 3/4 for both classes. A fixed per-stock price drops out of every gain. The positive centre-referenced contrast comes entirely from the three individual triples, so by itself it supplies no binding test.

## Test the free evolution

An independent two-label prediction checks the electric means at count one. For a sharp order on an active pair let 2d be the exchanged minus initial electric price. With g = π/4 and w² = g²+d² the transfer probability is h = (g sin w/w)². The expected change is 2dh. For the normalized odd superposition it is 2d²h/g by the same two-order rotation. Use the latter on links 4 and 8 of the signed superposition, the former for the centre branch and a moving edge vacancy. Equal charges give zero. Disjoint contacts preserve all other cuts. Averaging over the preparations predicts all twelve basis-input electric frequencies on each schedule taken together with their centre references.

Measure the active comparison again just as the second matching begins, and after four counts when the first matching returns. Here are contrasts using matched minority inputs. The last two columns use the normalized sum or difference with relative phase i.

| Contacts | Stop and generator | A | B | C | A+iB | A−iB |
|---|---|---:|---:|---:|---:|---:|
| Both schedules | 0 or 1, first | .01852 | .01852 | .01852 | .01852 | .01852 |
| Mobile | 1, second | .03503 | −.02370 | .13162 | .01296 | −.00162 |
| Parked | 1, second | .04987 | −.03854 | .06324 | .01296 | −.00162 |
| Mobile | 4, first | .02501 | −.02881 | −.35499 | .03271 | −.03651 |
| Parked | 4, first | .01534 | .02343 | .34900 | .05507 | −.01630 |

The parked comparison at count four is decisive. All three individual placements give a positive contrast. Reversing the phase at identical initial placement probabilities reverses the order. No assignment to the parked companion that depends only on its unchanged stock and cut can explain that reversal. On the mobile guide no continued cancellation of the companion interaction is assumed.

As a separate terminal check, project onto the span of all six original signed launch columns. For the ten displayed spread inputs at count four the return ranges from .02653 to .02964 with mobile ends and from .10370 to .21346 with parked ends. This is a stringent test of the original positions and signs. Failure need not mean physical breakup. These releases have yet to establish two persistent free bodies on a common rest standard.

The receipt orders the five probes on N followed by the same five on P. Its columns give the electric frequency, the six-column return and the first matching odd frequency, with the second matching odd frequency appended at count one. The end control is evaluated only at release. An absolute error of .0001 per probability including preparation and calibration gives contrast error below 4 × .0001 × (244/108 + 2π) < .00342. This resolves the first contrast and all four-count signs. It need not resolve the small −.00162 entries.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$p.exchange_ref"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_exchange_ref"
~~~

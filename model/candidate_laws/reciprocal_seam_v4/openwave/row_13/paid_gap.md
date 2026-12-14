# Can a second guide confirm a split without supplying one?

**Yes, on selected trials.** On each mobile nine a second guide prepared with zero probability of the target split lets the receiver announce it with certainty. The guide's conserved duration response increases on average while the active contact energy **falls**. Recording the path keeps both changes and destroys the reliability of the announcement.

[Calculation](paid_gap.py) · [Readings](paid_gap.json) · [Checks](test_paid_gap.py) · [Earlier transfer from an already separated donor](frozen_end.md#a-reversible-transfer-that-reaches-the-whole-guide)

## One trial

Take the first [mobile line](../row_14/mobile_charge.md) x of N or P after any free number of sweeps and at one chosen offset. Use two identical guides with the same clocks, parked companions at 1557806145, electric writes, faces held and four matched continuing records per sweep on holders 1557806147 through 1557806862. These are simulated follow-ups on Level 202 radius 7,904, release 20261203-electric-seams-v1, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac.

Ask S, the [gap question](singlet_cuts.md#an-extra-question-for-the-holders) restricted to **three positives each side**. The vacancy must separate the two alternating colour triples on ranks 123 and 456. The coherent binary detector keeps no further location or colour information. On separate copies measure p = ⟨x|S|x⟩ and set r = 1−p. Prepare the second guide in y = (I−S)x/√r, by keeping the negative answer on a fresh launch. The preparation succeeds with probability r. Other divisions can still pass.

On the first guide leave x untouched. Send the pair through the two coherent alternatives of doing nothing or exchanging the **entire** copies including their writes. Write W for the swap. The two ports have operators

    K = (I−rW)/(1+r),    L = √r (I+W)/(1+r).

A two-state control rotates the initial arm amplitudes to (1,√r)/√(1+r), applies W in the second arm, then takes outputs along (1,−√r) and (√r,1), normalized. The receiver announces a split only on K and a return of the second copy to x. The latter is a supplied coherent projector onto the calibrated line, stronger than one swap-sign outcome. The remaining first copy is

    (√r x−r y)/(1+r) = √r Sx/(1+r).

Hence the announcement has probability pr/(1+r)² per prepared pair. Multiply by r per attempt to prepare the second copy. Even among all successful port operators aI+bW followed by this same return test the rate is optimal for these inputs. Removing every unsplit amplitude forces b = −ra. On antisymmetric copies completeness requires Σ |a−b|² ≤ 1. The stated K attains equality.

| Per prepared pair or as indicated | N | P |
|---|---:|---:|
| Input split frequency p | .001506 | .003691 |
| Announcement per million, nominal | 376 | 923 |
| Split given announcement, immediately | 1 | 1 |
| Split given announcement, four free counts later | .4038 to .4234 | .4129 to .4215 |
| Mean gain of stationary response F, every trial | > .00018 | > .00025 |
| Mean loss of active energy, every trial before return test | .00037 to .00209 | .00137 to .00466 |

The table spans the four start offsets. The delayed test uses fresh trials without an immediate split readout. Every contact stays on. A delayed success can include recapture and another separation. The receipt lists x, y and the announced output in that order at each delay. Each visit lists the electric mean followed by the active odd rates in calendar order.

## What is transferred?

The route control is supplied with degenerate readout prices. W commutes with any identical sum H⊗I + I⊗H. Thus the operation preserves both the total [active generator](matched_receiver.md#one-local-exchange) and total [stationary response F](slot_floor.md) before the return test. The parked terms cancel. Count both ports, without conditioning. The first marginal becomes the mixture of x and y with weights 1/(1+r) and r/(1+r). Its gain in H is r(Hᵧ−Hₓ)/(1+r), precisely the second guide's loss. Use separate trials to read the active mean immediately before the scheduled visit by adding the electric cut squares divided by 108 and π/2 per odd rate. No return projection is made on these copies. The first guide loses active energy in all eight comparisons. The subsequent line projector commutes with F and can disturb the active mean.

In radians per four counts let f be the price of x under F. Write z = Sx/√p and f_z for its mean. Since Fx = f x, expanding y gives

    Fᵧ − f = p(f_z−f)/r,    gain = p(f_z−f)/(1+r).

The whole-inventory split floors 3.253 and 3.267 and first-line ceilings 3.007 and 3.125 prove the positive lower bounds. They cover the new vacancy orders created by the conditioning. These prices are source-derived angular responses. Their difference is **not** the mechanical work required for a successful separation. The receiver gives the opposite sign on the active energy, and the costs of preparing the donor, operating the coupler and recording the return are not measured.

## Distinguish the two mechanisms

Keep a record of which route was taken and ignore it. On the K and return announcement the first guide now has unnormalized mixture weights r and r² on x and y divided by (1+r)². The split probability given the announcement drops to p/(1+r), below .00186. The joint probability of announcement and split stays exactly pr/(1+r)². Both mean transfers stay the same. Even the unconditional split rate with either protocol is just p/(1+r), below p. Interference eliminates false positives. This test neither forces breakup on every attempt nor establishes an open escape channel.

A common stock offset, parked field or constant support price adds the same term to the two equal inventories and leaves all these transfers unchanged. The observations cannot distinguish that offset from a rest energy. [Companion attribution](../row_15/companion_gap.md) would require a different comparison.

## Resolution

The simulation uses the [two calibrated source sectors](../row_14/mobile_charge.md#verification-of-the-finite-comparison) and the registered visits on all 12,600 signed directions. The table gives nominal rates apart from the F inequalities. With .00001 total uncertainty on p both lower bounds on F survive. A route coefficient r in K set with this error, otherwise ideal preparation and projection, gives conditional split failure at most .00001²/(pr) < 10⁻⁷ by the orthogonality of Sx and y. The experimental calibration of the two guides and coherent detector is a separate premise.

For the active comparison allow .000003 norm error in x and hence .0000061 in y after normalization. A visit generator has norm below 8. Add .00001 per electric mean and odd frequency. The factor r/(1+r) ≤ 1/2 puts the total gain error below .00014 at exact r by the test, preserving the sign. The delayed trial predictions are for the specified prepared inputs. No measured sampling accuracy is presumed.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
python -B -m "$p.paid_gap"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_paid_gap"
~~~

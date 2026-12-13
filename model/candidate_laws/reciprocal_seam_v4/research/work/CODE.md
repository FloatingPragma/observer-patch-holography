# Can the paid crossing still deliver all twelve responses?

**Yes, on the original five-level code with the reserve retained coherently.** Holders A and B can recover the original [booked detector](../../GAUGE.md) after two matched comparisons with no arrival filter. An unread copy of the reserve made at arrival changes the result. This is a prediction for a supplied preparation on one bridge.

[Replay](code_check.py) · [Independent checks](test_code_check.py) · [Payment rule](rule.py) · [Cell and held reference](../../CELL.md)

## What the two holders record

A starts with label i of charge qᵢ in thirds, B with a vacancy. They agree on f = 0 and a reserve b = 9 in units of 1/18, identical for every label. On separate copies they can check B's load and the opposite signed link readings. On the coherent copies they keep both the link and reserve through the detector. The held four-stock reference retains its own links. The participants count from preparation without copying the label in flight.

Pay each exchange by setting b′ = b + f² − f′². Refuse it unchanged if b′ lies outside 0 through 9. This interval covers the entire f² + b = 9 sector of the [rule](rule.py). For each outward transfer the new f is −qᵢ and b is 9 − qᵢ².

| Input | qᵢ | Arrival reserve | Held sum of squares hᵢ |
|---|---:|---:|---:|
| Each colour | 1 | 8 | 23 |
| Weak upper | 0 | 9 | 14 |
| Weak lower | −3 | 0 | 14 |

Nine is the smallest common initial reserve for certain transfer of all five labels from f = 0. At eight the lower never leaves A. Both addresses have diagonal price (9 + hᵢ)/108 per comparison. The exchange generator (π/4)(1 − S_paid) therefore gives exactly S_paid in two comparisons after removing this phase. Each label arrives with probability one. The active electric work rises by qᵢ²/18 while the reserve loses the same amount.

Correct the **held** phase separately by exp(2i hᵢ/108) on the reference. The remaining amplitude exp(−2i·9/108) is common to every label. The transferred basis includes the received stock, link and reserve. The map therefore preserves every matrix unit on the five-level code. With equal input weights the joint test against the held reference passes with probability one. Copying the arrival reserve into an unread pointer separates the three charge classes. The test then passes with probability (3² + 1² + 1²)/25 = 11/25.

## Return and detector

On fresh copies B applies either original booked arm. For input i and output k the supplied driver takes qᵢ − qₖ. The paid return leaves

    f_out = qₖ − qᵢ,     b_out = 9 − f_out².

Every booked arm is block diagonal in colour and weak labels. Eleven of its thirteen allowed matrix positions have residual (0,9). The two weak flips have (±3,0). All returns are affordable. The final reserve is fixed by the final link, so tracing both leaves precisely the original interference sectors. A separate copy of the **arrival** reserve survives even when the final link is zero.

The [replay](code_check.py) sums the terminal probabilities separately for every residual record. It compares 120 charts × 157 trials × 24 blades × 2 arms with the hash-checked electric calibration, including the unread link on the last two blades. All **904,320** values agree within 5 × 10⁻¹². The largest observed error was 1.23 × 10⁻¹⁵ or less. No launch is discarded.

| Chart 30, rank tolerance 10⁻¹⁰ | Raw | Corrected arm | Joint | Maximum probability shift |
|---|---:|---:|---:|---:|
| Paid, held phase corrected | 9 | 10 | 12 | < 5 × 10⁻¹² |
| Held phase left in | 10 | 10 | 12 | .033179 |
| Arrival reserve copied, held phase corrected | 4 | 8 | 8 | .199219 |

The joint rank alone misses the phase error. The smallest joint singular value with the calibrated reference is .00410136. The calculations use exact preparations and numerical probabilities. They do not estimate finite-sample errors.

The original supplied turns still provide the twelve directions on this protected code. The free exchange alone resolves only the three charge classes through its link and reserve. The test assumes a coherent reference, phase calibration, a reversible driver that retains only net draw, and joint access to the received records. It does not price the driver, holding or readout, derive the turns from the reserve, establish the complete service on an enlarged interface or settle the physical global gauge group.

Run from the research root.

    m=model.candidate_laws.reciprocal_seam_v4.research.work
    .venv/bin/python -B -W error -m "$m.code_check"
    .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_code_check"

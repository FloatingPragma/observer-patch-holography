# Can a charged signal be weighed by an electric impulse?

**The seven holders recover an inertial coefficient of 2 in sweep and cell units.** They can do this from one push, an interference comparison across two links and two charge frequencies on separate calibration copies. The coefficient predicts the changes for five other pushes, a relative phase at rest and the phase change in flight. Changing just the exchange strength gives 3.464102. An additive price per lower remains invisible.

[Measurements](force.json) · [Calculation](force.py) · [Independent propagation](test_force.py) · [Localized measurement](local_force.md) · [Stationary gap test](shell.md) · [What pays for motion?](cycle.md)

## Which observers and which impulse?

Use the Level 1 sphere of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive provides the contacts. The launches, exterior fields and terminal measurements are simulated follow-ups. Select the path for alternating priority, a return for the circulation and enough space for the two-count measurement.

| Site x | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| Holder | 23 | 20 | 78 | 37 | 39 | 36 | 10 |

The measured contact priorities are 15, 23, 21, 24, 4, 5. Each holder counts its own continuing records from release including waits. The first count visits even left endpoints, the second odd ones. Together they give one sweep. A cell spans two links. The central comparisons at sites 2, 3 and 4 after one sweep use no reflection at a missing end. Do not infer a long flight or global time from this short experiment.

Prepare one negative lower among six identical colours and hold a compensating lower at holder 0 outside the path. With the lower at x, cut j from j to j+1 reads u+2 if x > j and u−2 otherwise, in thirds of the elementary charge. The test uses integer u only. Close the added circulation along 10–11–8–4–7–5–21–23. The receipt fixes the other exterior readings. A separate check sums the charges on all 80 holders. Hold the exterior and the face operations fixed during a trial.

Moving the lower one place right changes the electric part of the generator by

    F = [(u+2)² − (u−2)²]/108 = 2u/27

per count. This is a gradient, so the force points in the opposite direction. The [independent detuning calibration](../threshold_readout/origin.md) fixes the conversion into phase units. All locations pay their own electric price even when a nearby pair waits.

## Measure the impulse before assigning a mass

Start with equal positive amplitudes for the seven lower positions, each carrying its electric writes. In the interior a wave has the form exp(ipx) a[x mod 2] up to normalization, with separate coefficients for even and odd sites. Shifting both endpoints of a contact by two sites adds 2F times the identity to its two-word generator. A translated output therefore acquires exp(−2iF) per count relative to the translated input. After the two counts the momentum per link is **p = −2F modulo π**, starting from zero. The phase per cell is K = 2p. No dispersion or mass assumption enters this comparison.

On separate copies compare the lower amplitudes A and B at 78 and 39. A coherent test can use an end transposition through 37 with its electric writes and no surviving route mark. Read |A|², |B|², |A+B|²/2 and |A−iB|²/2. Subtract half the first two rates' sum from each of the last two for Re(A*B) and Im(A*B). Half its argument gives p in (−π/2,π/2]. All six pushes are in that range. Marking the lower's location before the terminal comparison erases the coherence. Without a resolved contrast there is no phase inference.

## Weigh the mode with ordinary charge frequencies

Now use fresh balanced releases at u = 0 with the **measured** spatial phase. This calibrates motion after a given momentum transfer. There is no physical switch in the middle of a launch. Use two preparations exp(ipx) times the following coefficients, normalized over the seven holders. Read only the chance of a lower at 39 after the first count.

1. Use even sites only. Multiply the probability by 4 to obtain B.
2. Use both parities equally. Multiply the probability by 7/2 and subtract from 1/2 to obtain H.

Write c = cos g and s = sin g for an unknown common exchange angle on the short positive branch 0 < g < π/2. The balanced gate on each pair is exp(−ig) times the matrix with diagonal c and off-diagonal i s, after dropping the common electric phase. Thus B = c² and H = cs sin p. The equal launch loses H entirely if it carries an unread copy of the starting location. A null H at nonzero p fails the inference.

On a third preparation take the even and odd coefficients √((1+d)/2) and √((1−d)/2). Require the even probability after one count to equal the initial odd probability in the same cell. The gate gives

    B d = H √(1−d²),     d = H / √(B²+H²).

The same equation makes the two outgoing coefficients proportional to the two incoming coefficients interchanged, with exp(ipx) factored out. The other parity restores them after the second count. The lower crosses from 37 to 39 with net probability equal to d times the incident cell probability. Subtract the count-one probability from the count-two probability at 39. With rightward transfer positive, the velocity v is d cells per sweep. The calculation independently recovers both possible invariant directions of the two-component comparison from three prepared axes and verifies their currents on fresh copies. The axis with positive real coherence at zero momentum fixes the branch.

For this measured family of modes the signed flow and the inverse curvature at rest obey

    v = sin p / √(cot²g + sin²p),
    M = lim(K/v) as K → 0 = 2 cot g = 2 sin p B/H.

The last expression extracts M at finite p **without** substituting the declared g. With momentum per link and velocity in links per count the corresponding coefficient is cot g = 1. The change of units affects both the spatial phase and the duration.

## Separate the motion of the mode from the motion of the launch

| Integer u | p per link | Resolved mode speed | Mode weight in the central cell | Current on the reproduced output | Phase W per sweep |
|---:|---:|---:|---:|---:|---:|
| 1 | −.148148 | −.146025 | .999306 | −.169917 | .021789 |
| 2 | −.296296 | −.280277 | .997543 | −.311774 | .085356 |
| 3 | −.444444 | −.394994 | .995382 | −.410015 | .185932 |

Reversing the push reverses both currents and leaves the phase and weight unchanged. All six measured M values are 2 to numerical accuracy. The high weight of the selected mode does not permit dropping the other amplitude. To test this, measure the two-component relation between 78 and 37 after the impulse. Prepare a fresh balanced plane with that measured relation and momentum. The actual current in the fourth numerical column includes interference with the other mode. Substituting that current for v would bias the inferred mass. These are local responses of a prepared extended signal. The [localized two-site test](local_force.md) uses another detector.

For the first setting the translation contrast is above .12. With absolute error ε per terminal probability, its complex error is at most 2√2 ε, giving phase error at most ½ asin(2√2 ε/|A*B|). At exact prepared phases the two calibration errors are at most 4ε and 3.5ε. The interval calculation combines these extrema. At ε = 10⁻⁵ the first setting gives **1.99733 < M < 2.00267**. This assumes the intended aperture, branch, phase settings and gate family. A calibration using an estimated phase must use the actual programmed phase in B and H and budget any mismatch. These are precision requirements, with no claims about achieved shot counts.

## Predict an independent phase reading

On the balanced guide a plane sees matrices with off-diagonal terms i s exp(±ip), the signs interchanged on the second layer. The determinant and trace of their product give the two phases relative to uniform,

    W₋(p) = 2g − 2 asin(sin g cos p),    W₊(p) = 4g − W₋(p).

Indeed dW₋/dK = v and W₋ = K²/(2M) + O(K⁴). Use g = atan(2/M) from just the +1 calibration. At the other five integer settings the calibrated electric gradient predicts p and hence v and W₋. At p = 0 the predicted relative multiplier of the two modes is exp(−4ig) = −1.

To check the phases, mix the normalized uniform pattern and the normalized test wave as U + z V for z = 1, −1, i, −i. At stops zero and two, multiply each normalized detection frequency at 78 by its input norm squared and by conjugate(z)/4, then sum. The ratio of the two sums is exp(−iW). At rest take the alternating pattern for V. Every beat in the receipt agrees, including the stationary minus sign. The weighted sum has absolute error at most 2ε for exact input norms. Use its measured magnitude in bounding the argument. Phase at π is only defined modulo whole turns.

**What this buys.** A charged propagation experiment determines an inertial coefficient and predicts another measurable phase difference on the same law. The [source action](../../research/observer_clock/ACTION.md) uses these frequencies as conjugates, with the relative phase convention fixed by the uniform release. Giving each lower a constant extra price shifts both amplitudes equally. The holder records cannot see it. No selected electron, absolute rest energy, calibrated speed in metres per second or transfer of these numbers to the two nines follows. Even [the electric work and kinetic phase](cycle.md) need a separate comparison.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$m.force" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_force"
~~~

Omit `--mounted` for the deposited chart.

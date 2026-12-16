# What an absolute electric reference saves

**2a · Three field writes suffice, and two can fail.** Use the
[exterior panel](hidden_face.md) on the [paired BK and DL preparation](paired_work.md),
with unknown initial magnetic entries and arbitrary balanced electric
circulations. Keep certain absolute electric readings as well as the
increments. No detector touches B,K,D,L. The three-write result needs
neither a fourth increment nor a blank. It tests signed field work in
the registered convention independently of the local matter signs.

[Coefficients and cases](exterior_zero.json) · [Decoder](exterior_zero.py)
· [Exact tests](test_exterior_zero.py)

## Records

After field write one book jumps (j,−j) on (BK,DL), |j|=3 in thirds.
After write two undo both. Each exterior holder counts field writes
from the matched launch. These are simulated follow-ups with supplied
bookings, stocks and synchronization.

* Keep the eleven absolute electric values after write one listed by
  oriented endpoints in `first`. Each triple gives two IDs and a weight.
* With both jumps supplied, use **1,7,1** increments on writes one,
  two and three. The first and last are Y→X (1597177786→1597177765).
  To infer both jumps instead use **5,14,5**. The receipt indexes the
  [fourteen taps](hidden_face.py) from zero. If deriving increments by
  subtraction, retain launch values on YX alone or on YX, GA, JA, FE
  and EH respectively, and both endpoints in time of each later increment.
  Equivalently, given increments alone, calibrate the eleven launch
  values on the same `first` taps and add their first increments to
  reconstruct the eleven absolute values.
* Use nine exterior charges (A,C,E,H and the five other IDs in
  `exterior`), already specified for the two preparations. Otherwise
  read them in thirds. Use Gauss balance on the registered graph with
  no additional uncounted flux. The jumps fix the four `inferred`
  charges since only −3 and 0 in the vacancy/single alphabet differ
  by three.

These counts are sufficient for this decoder. No minimum number of
ports is claimed. With exact charge labels the inferred works are
−1/36 and +1/36. Starting preparation I instead with integrated magnetic
entries +3 and −3 on faces 3 and 7 gives **23/324**.

## Why the unobserved face drops out

Write C for oriented face incidence, H=diag(1/(9 area)), U=2I−HCCᵀ.
Use z equal to integrated magnetic entry divided by three times area.
The increment at every unbooked tap is Cᵀz. Let E₁ be the field just
before booking, s=HC times the first booking vector. Then

    z₁−z₂ = HC E₁+s,      z₃+z₁ = U z₂+s.

Put p(z)=z₃ᶠ−zₒᶠ for the difference between face 3 and the opposite
face o at YX. Thus yᵢ=−p(zᵢ) is the YX increment at date i. Let
t(z)=z₃ᶠ+z₈ᶠ−2z₇ᶠ, c=t+18pU, v=t−14p. The two-stroke work obeys

    W/(χ j) = t(z₁+z₂)
            = v HC E₁ + 2c z₂ + 22 y₁ + 14 y₂ + 36 y₃ − 28 j/9.

To see this, substitute t=v+14p on z₁−z₂ and t=c−18pU on 2z₂.
The source term is (t+22p)s since the entries on 3,8,7 are
(−j,−j,2j)/9. The exterior increments give c z₂ by the
[hidden-face cancellation](hidden_face.md). If needed the same
panel gets the jumps from z₃+z₁−Uz₂. It uses only the two visible
side differences from reference face 6.

All four faces in v have unit area. In 9v HC E₁ the oriented loops
3,8,7,o therefore have weights −13,1,−2,14. Subtract the vertex
gradient with potentials in `exterior` and `inferred`, zero elsewhere.
The [code](exterior_zero.py) verifies on every affected link that
exactly the eleven `first` coefficients remain. Add back the potentials
times the charges by Gauss balance and divide by nine.

The absolute coefficient sums for each inferred jump and the work
row on increments are 145/2 and 132 respectively. The first absolute
row adds 168/9. Thus errors strictly below 1/290 per raw electric
answer suffice for the two original work signs, even allowing twice
that error on differences. Use the direct first absolute readings and
round each inferred jump first. If the first absolute readings are instead
assembled from an independent launch reference and differences with up to
twice the raw error, use 1/320 since 264 + 3 × 168/9 = 320. These are
resolution requirements.

## Why two writes can fail even with every exterior electric baseline

Let h be one on face 7 and zero elsewhere. If needed remove its area
mean on a closed chart. Add −Cᵀh to the initial electric field and
h−HCCᵀh to initial z. Every charge stays fixed. The changes in z on
writes one through three are h, h, h−HCCᵀh. All edges of face 7
touch B,K,D or L, so even the absolute exterior fields agree through
write two. At three YX differs by −1/9, and W changes by −12χ for
j=3. The test checks the actual local field steps and both booking
cost changes. The initial firing-link fields and magnetic readings
are allowed to vary here. The two-write result with calibrated zero
magnetic start is unaffected. The [two certain releases](return_six.md)
give an additional constraint absent here.

**2b · Limit.** These records compare work on the field. They do not
measure controller losses, proper time or a geometric response.

Reproduce from RER with
`python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.exterior_zero`.

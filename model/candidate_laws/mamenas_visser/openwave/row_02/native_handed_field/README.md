# A cold clock makes native gateway signs sensitive to polarity

The two nondegenerate archived gateways connect 187/10 to 185/8 and 1643/8 to 1642/10. After heralding a cold mark and a cold clear stock, the first retained sign prepares two coherent placements. A separate test uses the registered turn once at the target or once at the lender. The ordinary terminal swap sign is identical under those two tests when there is no oriented reference. Two independently clocked reference arms hold a further four full turns, alternately at the target and the lender. The final native sign distinguishes the two test holds. [Design](DESIGN.md) · [Archived native stock](../native_lender_calibration/README.md) · [Complete sign and work banks](records.json.gz)

For reference phase (r) and test phase (phi), the two same-sign probabilities are ((1+cos(r-phi))/2) and ((1+cos(r+phi))/2). Their difference is (sin rsinphi), and their average is even in (phi). The independently clocked reference sets the sign of (sin r). The two laboratories record an odd probability from +0.129926 to +0.131238 for the target hold and from −0.130984 to −0.129980 for the lender hold. The corresponding inferred signed energy spans +0.189583 to +0.191373 and −0.191169 to −0.189515 per native exposure, with simultaneous 99% radius below 0.014672. The common hold, written intermediate address, and ordinary first delivery suppress the odd response. The degenerate archived gateway supplies no handed clock on this hold.

## A separate native contact receiver

The clear neighbouring stocks at 185/6 and 1642/7 are authenticated in the sphere words and cold-heralded in their own independently clocked internal seams. On each gateway two retained comparisons with that third stock sit between the first and last gateway signs. The receiver uses the four actual native comparison signs. It uses no extra quadrature or controlled hold in the sign readout itself. In the fixed outcome (+,-,-,+), the two test holds differ in probability by 0.012427 to 0.012573 across both gateways and stations, with simultaneous radius below 0.001398. Replacing the cold reference with its upper line gives 0.002861 to 0.003119. Copying the intermediate charge address removes the difference in the exact law. The degenerate gateway and its independent 185/5 reference also have zero exact contrast. Conjugating all of the travelling and reference stocks preserves the counts. The sign is determined relative to the held cold clock.

## What work is recorded

The midpoint estimate uses separate native sign banks on the selected generator at entry and at the held cut. The population records give the directed charge current. A separate spectral energy comparator reads the generator at the start, held cut and terminal stage and reports signed work. The booked target hold places the clear and marked cold lines at about −0.675116 and −0.484861. Their difference, +0.190255, is the expected work per loan, with the opposite sign on a successful refund. Holding the lender reverses that work. The common hold gives zero. All comparisons use blank, single and paired lots, and retain the original refusal distributions.

- The paired retained lot leaves 524,616 and 524,853 unresolved charge returns across 1,048,576 original starts per station. The terminal work is +0.095187 and +0.095230 per start under target hold. The lender hold gives −0.095188 and −0.095229.
- Ordinary forward delivery has zero outstanding charge or resolved work. Ordinary reverse delivery leaves the native loans outstanding and retains about 0.1902 units per paired start under target hold.
- The four-lot connected outstanding work is compatible with zero within 0.004316. The energy records on completed refunds include zero net work.

On the two cold placements the target-only generator and the swap have commutator norm 0.190255. The common generator commutes. The controlled asymmetric hold and the retained comparison must therefore be part of the work ledger. This establishes a signed clock comparison with an independently oriented native contact receiver and a controlled placement-energy balance. It identifies no autonomous electromagnetic field, native switching-work meter or absolute cold-sector rest energy. [Finite odd and even identities and work balance](NativeHandedField.lean)

## Replay

From the repository root:

```sh
python -m model.candidate_laws.mamenas_visser.openwave.row_02.native_handed_field
```

Add `--archive PATH` to authenticate the sparse archive rows against the formation disk. All detector banks are seeded draws on the declared native-contact and controlled work instruments. Run the finite check from `Lean/`.

```sh
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/native_handed_field/NativeHandedField.lean
```

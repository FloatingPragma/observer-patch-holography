# One material count beside the two sources

**Reversing the surveyed direction reverses the [rim vector](pair_rim.md).
The independently released probe gives the same answer.** Allowing a
controller to select its initial electric field can reproduce both the
sign and the fourfold distance ratio even with the sources switched off.

## 2a · A detector that resolves the sign

Use the [Level 4 charged guide](../row_23/guide_price.md) of release
20261203-electric-seams-v1, seed 2026120113, manifest SHA-256
<code>c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6</code>.
These are simulated follow-ups. At the first continuing write after
release at 1239, measure transfer of the lower to 1238 with probability
$p$. On fresh copies measure the odd full exchange including the electric
write, with probability $u$. Keep all attempts. With independently
calibrated $g=\pi/4$, conservation on this contact gives the signed
diagonal price increment $D=g(1-2u)/p$ in radians per write.

Two balanced preparations with different exteriors give
$f=-1,-2$ on this link. Both give $p=0.49996645$. The odd rates
are 0.49115865 and 0.50884135 respectively, resolving $D=+1/36,-1/36$
with exact calibration. Errors below .008 per odd rate suffice for the
sign. These are required precisions.

## 2b · What is shared?

Run the two signed sources separately from this path with fixed probe
load. The survey chooses records for B at either side and separation
$d=1/16,1/8$. Its clock labels never select the probe stop. By the
[registered exchange](../../SPEC.md#the-local-comparison) both guide
colours have charge +1 in thirds. Their exchanges leave the electric
readings fixed. There is no common active link, changing exterior or
feedback. The generator is a sum on separate factors. Thus every
probe-only effect pulls back to the same operator times the identity
on the guides, at every matched count. This holds for loaded and blank
guides alike. The [test](test_rim_probe.py) checks both one-count effects
on the full two-order colour block and replays the opposite surveys.

For a false positive, let the controller see the survey side
$s=\pm1$ and choose $f=-1$ with probability
$(1+s/(16d)^2)/2$, otherwise $-2$. Pool all trials. Since $p$ is
unchanged, the half-difference of the two signed scores is $1/36$ then
$1/144$. This mixture has no single detuning. Recording the initial field
or choosing the survey side privately after fixing the probe load
exposes the control.

The price reading tests a local energy difference. Recoil would require
an independent momentum comparison or a theorem transferring the
[flux](rim_impulse.md) to that comparison. The null holds for these
separate releases and clocks. It leaves open a shared geometry obtained
from other records or a material probe that actually encounters a source.

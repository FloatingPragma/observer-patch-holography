# Can the detector supply the bit on its own?

Janus Balance, OPH-09. Janus is the reference candidate and the final law is unknown. This is a separate forecast following the [setting test](TAG_PLAN.md). Use the same two chart sizes, schedule rotation, reader, full audit and 120 complete releases per cell. Start at 18600000 plus 1000 per level, adding 10000 for the public control.

## 1 · Substrate

Use one sign already compared at the launch. The detector asks the first input about one of the four possible directions. Call its answer $b$. It publishes the selected turn and $x$, the product of $b$ with a fair private mask. Use direction 4 for positive $b$ and 5 for negative $b$ for the second reset, keeping the sign $d$. In the control make the same choice using the already delivered $x$. Neither choice gets a new ticket, port, comparison or release. Check that the ordinary opening is unchanged and that both arms have identical records before the second reset when replayed with the same seed. Use paired runs for that implementation check only.

## 2a · Observer measurements and effective fields

Use the first neighbour's opening sign as before to decide the turn. Use each home's **own** opening $x$ to predict the reset label, then group by whether it matches question $j$. For $g=1/\sqrt5$, $s=(1+g)/2$ and $v=(1-g)/2$, predict $s$ for every mean $dy$ on the retained private answer. For the public control expect $s+v,s-v$ without the turn and $s-3v/5,s+3v/5$ with it, matches first. Pooling over matches should give $s$ in both arms. Reject the opposite forecast on both unturned splits at 80 homes. Also require no negative $dy$ in the unturned matching public control. No fit or selection on the private answer.

Test all 16 split and eight pooled predictions at simultaneous 95 percent radii $\sqrt{2\log(960)/N}$ under the independent ideal ticket law. Report overlap and misses at both sizes.

## 2b · Shared readings

Compare the opening lists of observers 0 and the last home. Use copies from direct neighbours for all later readings. The observer test has no access to the private comparison, controller state or seed. Even exact agreement can leave the private and fresh fair choices tied.

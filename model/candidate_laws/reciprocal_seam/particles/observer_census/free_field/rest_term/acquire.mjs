// Acquire electric readings with the unmodified Collider. Do not pass
// magnetic values or coefficients of the wave equation to the inverse.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { gunzipSync } from 'node:zlib';
import { pathToFileURL } from 'node:url';
const { SphereField } = await import(pathToFileURL(process.argv[2]));
const read = (file) => readFileSync(new URL(file, import.meta.url));
const patches = JSON.parse(gunzipSync(read('patches.json.gz')));
const pairs = JSON.parse(read('../pairs.json'));
const value = (n, d = 1n) => ({ n: BigInt(n), d: BigInt(d) });
function rational(a, b) {
  if (!a) return '0';
  let x = a < 0n ? -a : a,
    y = b;
  while (y) [x, y] = [y, x % y];
  return b === x ? String(a / x) : String(a / x) + '/' + String(b / x);
}
function draw(p, i, shot) {
  const [a, , , b, , , , , strict] = p.taps[i];
  if (!strict) return 0;
  const src = Buffer.alloc(32);
  [2026120202, shot, Math.min(a, b), Math.max(a, b)].forEach((v, j) =>
    src.writeBigUInt64LE(BigInt(v), 8 * j),
  );
  const bit = createHash('sha256').update('reciprocal-seam-electric\0').update(src).digest()[0] & 1;
  return (bit ^ Number(a > b) ? 0 : -3) - p.before[i];
}

function study(p, pair) {
  const { left, right, corners, taps, e, complete } = p;
  const chart = { left, right, corners, faces: corners.length };
  const open = (r) => new SphereField(chart).load(r.map((n) => value(n)));
  const sides = corners.map(() => []);
  left.forEach((f, i) => {
    sides[f].push([i, 1n, right[i]]);
    if (right[i] >= 0) sides[right[i]].push([i, -1n, f]);
    assert.equal(draw(p, i, 0), e[i]);
  });
  const around = (f) => [f, ...new Set(sides[f].map((t) => t[2]))];
  const ring = [...new Set([...around(0), ...around(1)])].sort((a, b) => a - b);
  assert(ring.every((f, i) => f === i));
  const turn = (field, f) => sides[f].reduce((sum, [i, z]) => sum + z * field.E[i], 0n);
  const circ = (field, f) => rational(turn(field, f), field.den);
  const centers = (f) => [circ(f, 0), circ(f, 1)];
  const loadB = (f, amount = 1) => new SphereField(chart).kickFace(f, value(amount));
  function sample(field, h = 3) {
    const before = centers(field);
    field.step(value(1, h));
    const mid = ring.map((f) => circ(field, f));
    field.step(value(1, h));
    return [before, mid, centers(field)];
  }
  const standard = [],
    slower = [];
  for (const f of [0, 1]) {
    const star = new SphereField(chart);
    for (const j of around(f)) star.kickFace(j);
    const other = sides[f].map((x) => x[2]).find((g) => g > 1);
    assert(other !== undefined);
    for (const pulse of [loadB(f), star, loadB(other)]) {
      standard.push(sample(pulse.clone()));
      slower.push(sample(pulse.clone(), 4));
    }
  }
  const weights = pair[8].map((row) => BigInt(row[7]));
  const projection = (f) =>
    rational(
      weights.reduce((s, w, i) => s + w * f.E[i], 0n),
      f.den,
    );
  // The sharp witness for each alternative is local to this pair.
  const shots = pair[7].map(([x, k]) => {
    const f = open(e.map((v, i) => (k === 0 ? v : draw(p, i, k))));
    assert.equal(projection(f), String(x));
    const readings = [projection(f)];
    for (let j = 0; j < 6; j++) readings.push(projection(f.step()));
    return [k, readings];
  });
  const a = pair[5] / Math.min(pair[4], pair[5]),
    b = pair[4] / Math.min(pair[4], pair[5]);
  const trapped = loadB(0, a).kickFace(1, value(-b));
  const plus = loadB(0),
    minus = loadB(0, -1),
    blank = new SphereField(chart);
  const source = new Set(taps.slice(0, weights.length).flatMap((t) => [t[0], t[3]]));
  const disjoint = (i) => !taps[i][6] && !taps[i][7] && !source.has(taps[i][0]) && !source.has(taps[i][3]);
  const remote = [];
  for (let n = 1; n <= 3; n++) {
    plus.step();
    minus.step();
    blank.step();
    trapped.step();
    for (let i = 0; i < left.length; i++) {
      assert(plus.E[i] * minus.den === -minus.E[i] * plus.den && blank.E[i] === 0n);
      if (left[i] <= 1) continue;
      assert.equal(trapped.E[i], 0n);
      if (!disjoint(i)) continue;
      // Ring one is guaranteed at step 2. Ring two requires all true second neighbours.
      if (n === 1 || (n === 2 && left[i] >= ring.length)) assert.equal(plus.E[i], 0n);
      if (
        ((n === 2 && left[i] < ring.length) || (n === 3 && complete && left[i] >= ring.length)) &&
        plus.E[i]
      ) {
        remote.push([i, n, rational(plus.E[i], plus.den)]);
      }
    }
  }
  // Change just one strict source within the complete first-step dependency
  // of a disjoint receiver. The remainder of the sphere need not agree.
  const actual = open(e).step();
  let sharp = null;
  outer: for (let i = 0; i < weights.length; i++)
    if (e[i]) {
      const [x, , , y] = taps[i];
      for (let j = 0; j < weights.length; j++)
        if (j !== i) {
          const [u, , , v, , , fu, fv] = taps[j];
          if (fu || fv || [u, v].some((z) => z === x || z === y)) continue;
          const deps = [...new Set([...sides[left[j]], ...sides[right[j]]].map((t) => t[0]))];
          if (!deps.includes(i)) continue;
          const changed = e.slice();
          changed[i] = 0;
          const probe = open(changed).step();
          if (probe.E[j] * actual.den === actual.E[j] * probe.den) continue;
          const strict = deps.filter((k) => k !== i && taps[k][8]);
          let shot = 1;
          for (; shot <= 65536; shot++)
            if (!draw(p, i, shot) && strict.every((k) => draw(p, k, shot) === e[k])) break;
          assert(shot <= 65536, 'No matched shot');
          const test = open(e.map((v, k) => draw(p, k, shot))).step();
          assert.equal(test.E[j] * probe.den, probe.E[j] * test.den);
          sharp = [i, j, shot, rational(actual.E[j], actual.den), rational(test.E[j], test.den), deps.length];
          break outer;
        }
    }
  return { standard, slower, opening: complete ? sample(open(e)) : null, shots, remote, sharp };
}
assert.equal(patches.length, pairs.length);
process.stdout.write(JSON.stringify(patches.map((p, i) => study(p, pairs[i]))));

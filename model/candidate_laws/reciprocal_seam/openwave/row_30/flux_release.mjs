// Fresh matched preparations on one enrolled Level 202 face.
// The collider executes the material terms and reversible rational face steps.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFile} from 'node:fs/promises';
import {ElectricField, materialTerms, rational, showFraction}
  from '../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const load = url => readFile(new URL(url, import.meta.url));
const json = async url => JSON.parse(await load(url));
const digest = buffer => createHash('sha256').update(buffer).digest('hex');
const wasm = await load('../../../../../../large-defect-collider/docs/LSS/engine/lss.wasm');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
assert.equal(kernel.electric_abi_version(), 1);
const fixture = await json('../row_01/closed_cut/results.json');
const patch = (await json('../row_29/finite-pulse.json')).level_202_slice;
const [donor, home] = patch.birth.map(BigInt);
const loop = patch.closed_booked_route.map(BigInt);
const [red, green, blue] = patch.compensators.map(BigInt);
const ring = loop.map((site, i) => [site, loop[(i+1) % loop.length]]);
const edges = [...ring, [donor, home], [donor, red], [donor, green], [red, blue]];
const sites = [...new Set(edges.flat())];
const rows = fixture.archive.native_rows;
assert.equal(patch.slice_manifest_sha256, fixture.archive.run_digest);
assert.equal(loop.length, 6);
assert.equal(loop[0], home);
for (const [a,b] of edges) {
  const slot = rows[a][3].findIndex(x => BigInt(x[0]) === b && x[5]);
  assert(slot >= 0);
  const back = rows[b][3][rows[a][3][slot][1]];
  assert.deepEqual([BigInt(back[0]),back[1],back[5]], [a,slot,true]);
}
assert.deepEqual([rows[donor][0], rows[home][0]], [2,0]);
const birthSlot = rows[donor][3].find(x => BigInt(x[0]) === home);
assert.equal(birthSlot[2] >> 4, 1);

function checkGauss({stocks,field}) {
  for (const site of sites) {
    assert.deepEqual(field.enclosed([site]), rational(kernel.electric_charge_thirds(stocks.get(site))));
  }
}

function branch(stock, index) {
  const stocks = new Map(sites.map(site => [site,0]));
  for (const [id, code] of [[donor,6],[red,1],[green,2],[blue,3]]) stocks.set(id,code);
  const field = new ElectricField(edges, [loop], [
    [donor,red,rational(-2)], [donor,green,rational(-1)], [red,blue,rational(-1)],
  ]);
  const arm = {stocks, field};
  checkGauss(arm);
  const chosen = materialTerms(kernel,'repair',6,0).findIndex(t => t.coin === 0 && t.right === stock);
  assert(chosen >= 0);
  const birth = field.compare(kernel,'repair',stocks,donor,home,chosen);
  assert.equal(Math.abs(birth.term.amplitudeHalves), 1);
  for (let i=0; i<index; ++i) field.compare(kernel,'exchange',stocks,...ring[i],0);
  assert.equal(stocks.get(loop[index]), stock);
  checkGauss(arm);
  return arm;
}

function fieldWord(field) {
  return [...edges.map(([a,b]) => showFraction(field.read(a,b))),
          ...[...field.faces.values()].map(face => showFraction(face.magnetic))];
}

function release(arm, waits) {
  for (let t=0; t<waits; ++t) {
    for (const [a,b] of edges) {
      const reading = arm.field.compare(kernel,'repair',arm.stocks,a,b,0);
      assert.deepEqual([reading.term.left,reading.term.right],reading.before);
      assert.deepEqual([reading.term.amplitudeHalves,reading.term.changeThirds,reading.term.coin],
                       [2,0,null]);
      assert.deepEqual(reading.outward,reading.prior);
    }
    arm.field.step();
    checkGauss(arm);
  }
  return arm;
}

function translate({stocks,field}) {
  // Five booked exchanges on an open path implement the six-cycle permutation.
  for (let i=loop.length-2; i>=0; --i) {
    assert.equal(field.compare(kernel,'exchange',stocks,...ring[i],0).term.amplitudeHalves, 2);
  }
  checkGauss({stocks,field});
}

function translationFringe(overlaps, m) {
  // Contraction with coefficients exp(-2πimx/6)/√6. Tabulate the six
  // roots as (2 Re, 2 Im / √3), so the quadratures and probabilities are exact.
  const roots = [[2,0],[1,1],[-1,1],[-2,0],[-1,-1],[1,-1]];
  let real = 0, imag = 0;
  for (let x=0; x<loop.length; ++x) {
    if (!overlaps[x]) continue;
    const y = (x+1) % loop.length;
    const power = ((m*(y-x))%6+6)%6;
    real += roots[power][0];
    imag += roots[power][1];
  }
  const denominator = 2*loop.length;
  return {m, real:showFraction(rational(real,denominator)),
          imaginary_coefficient_of_sqrt3:showFraction(rational(imag,denominator)),
          plus_probability_X:showFraction(rational(denominator+real,2*denominator)),
          plus_probability_Y:['1/2',showFraction(rational(imag,2*denominator))]};
}

function compare(stock, waits, undo) {
  const overlaps = [];
  const changedField = [];
  for (let x=0; x<loop.length; ++x) {
    const arm = branch(stock,x);
    const initial = fieldWord(arm.field);
    release(arm,waits);
    changedField.push(!sameWord(initial,fieldWord(arm.field)));
    const next = release(branch(stock,(x+1)%loop.length),waits);
    if (undo) {
      for (let t=0;t<waits;++t) {
        arm.field.step(rational(1,3),true);
        next.field.step(rational(1,3),true);
      }
    }
    translate(arm);
    assert.deepEqual(arm.stocks,next.stocks);
    overlaps.push(sameWord(fieldWord(arm.field),fieldWord(next.field)));
  }
  const count = overlaps.filter(Boolean).length;
  const expected = (stock === 4 || waits === 0 || undo) ? 6 : 0;
  assert.equal(count,expected);
  return {waits,undo_field_before_read:undo,matched_translation_arms:count,
          changing_field_words:changedField.filter(Boolean).length,
          translation_fringes:[0,1,2].map(m => translationFringe(overlaps,m))};
}

function sameWord(a,b) {
  return a.length === b.length && a.every((value,i) => value === b[i]);
}

const readers = {};
for (const [label,stock] of [['upper_neutral',4],['lower_charged',5]]) {
  readers[label] = [compare(stock,0,false),compare(stock,1,false),
                    compare(stock,4,false),compare(stock,4,true)];
}
assert(readers.lower_charged[1].changing_field_words > 0);
const report = {release_law_sha:'161baf823dbdb809627b254cf5c2020964460dc2',
  collider_wasm_sha256:digest(wasm),field_js_sha256:digest(await load(
    '../../../../../../large-defect-collider/docs/LSS/electric-field.js')),
  source_chart_manifest_sha256:fixture.archive.run_digest,birth:patch.birth,
  enrolled_face:patch.closed_booked_route,external_colour_references:patch.compensators,
  sector_and_reader:'Heralded one-stock placements, coherent preparation and controlled cyclic translation on fresh replicas; no intermediate copies of paths or field.',
  phase_readout:'Ideal coherent read computed from complete collider output words. The calculation gives equal-amplitude field histories no extra dynamical phase. Y probability is reported as [constant, coefficient of sqrt(3)].',
  free_matter_transfer_amplitude:'1 on original placement, 0 elsewhere',
  neutral_relative_eigenphase_per_wait_for_modes_0_1_2:['0','0','0'],
  time_unit:'one fixed sweep and one free face step h=1/3; physical duration unassigned',
  spatial_unit:'one booked shift of the six enrolled sites; physical wavelength unassigned',
  readers};
const output = JSON.stringify(report,null,2)+'\n';
if (process.argv.includes('--verify')) {
  assert.equal(output,await readFile(new URL('flux-release.json',import.meta.url),'utf8'));
  console.log('Verified neutral and charged releases, three phase settings and the inverse-field control.');
} else {
  process.stdout.write(output);
}

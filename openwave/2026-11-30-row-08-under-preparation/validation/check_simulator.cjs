const fs = require('node:fs');
const vm = require('node:vm');
const path = require('node:path');
const assert = require('node:assert/strict');
const crypto = require('node:crypto');

const html = fs.readFileSync(path.join(__dirname, '..', 'simulator.html'), 'utf8');
const raw = html.match(/<script id="records" type="application\/json">([\s\S]*?)<\/script>/)[1];
const code = html.match(/<script>([\s\S]*?)<\/script>/)[1];
assert(!/\bfetch\s*\(|XMLHttpRequest|WebSocket/.test(code));
assert(!/<script[^>]+src=/.test(html));
assert(html.includes('90ac4204bdada0145c3ace0bc8599ff4e0d5845b'));
assert(html.includes('unidentified'));
const defaults = {model: 'native', seed: '20261129', batch: '10000', lab: '0'};
const ids = new Set([...html.matchAll(/\bid="([^"]+)"/g)].map(m => m[1]));
const nodes = {};
const document = {
  getElementById(id) {
    assert(ids.has(id), 'Missing element: ' + id);
    return nodes[id] ??= {
      value: defaults[id] ?? '', textContent: id === 'records' ? raw : '',
      innerHTML: '', className: '', addEventListener(name, fn) { this[name] = fn; }
    };
  },
  createElement() { return {click() {}}; }
};
const context = vm.createContext({document, console, Blob, URL, setTimeout});
vm.runInContext(code, context, {timeout: 10000});
const api = context.PREVIEW_TEST;
api.draw(100000);
const native = api.summary();
assert.equal(native.drawn, 100000);
assert.equal(Object.values(native.ledger).reduce((a, b) => a + b, 0), 100000);
assert(native.material > 200 && native.material < 450);
assert.equal(native.positive, native.material);
const archive = api.archive();
assert.equal(archive.total, 67108864);
nodes.model.value = 'zero_generator';
api.reset();
api.draw(100000);
const control = api.summary();
assert.equal(control.drawn, 100000);
assert.equal(control.material, native.material);
assert.equal(control.positive, 0);
assert.equal(Object.values(control.ledger).reduce((a, b) => a + b, 0), 100000);
console.log(JSON.stringify({
  html_sha256: crypto.createHash('sha256').update(html).digest('hex'),
  native: JSON.parse(JSON.stringify(native)),
  zero_generator: JSON.parse(JSON.stringify(control)),
  archived_original_starts: archive.total,
  no_network_code: true,
  source_and_scope_visible_in_html: true
}, null, 2));

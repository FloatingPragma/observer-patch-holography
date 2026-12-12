// Recover the static fields on the two charged contact words from the native release.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

const preparation = JSON.parse(readFileSync(0, "utf8"));
const root = pathToFileURL(resolve(process.argv[2], "docs/LSS") + "/");
const digest = value => createHash("sha256").update(value).digest("hex");
const wasm = readFileSync(new URL("engine/lss.wasm", root));
const reader = new URL("electric-field.js", root);
assert.equal(digest(wasm), "2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916");
assert.equal(digest(readFileSync(reader, "utf8").replaceAll("\r\n", "\n")),
  "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");

const { ElectricField, rational, showFraction, materialTerms } = await import(reader);
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;

function readContact(empty, branch) {
  const { edges, faces, gradient } = preparation;
  const initialField = edges.map(([a, b], i) => [a, b, rational(...gradient[i])]);
  const field = new ElectricField(edges, faces, initialField);
  const stocks = new Map(preparation.stocks.map(([site, label]) => [BigInt(site), label]));
  const fieldWord = () => edges.map(([u, v]) => showFraction(field.read(u, v)));

  function apply(operation, a, b, outcome = 0) {
    const record = field.compare(kernel, operation, stocks, a, b, outcome);
    assert.deepEqual(record.peer, rational(-record.outward.n, record.outward.d));
    for (const [site, label] of stocks) {
      assert.deepEqual(field.enclosed([site]), rational(kernel.electric_charge_thirds(label)));
    }
    return record;
  }

  const [source, partner] = preparation.birth;
  const birth = apply("repair", source, partner, branch);
  if (birth.term.left !== 5) apply("exchange", source, partner);
  const route = empty ? [...preparation.route, ...preparation.park] : preparation.route;
  for (let i = 1; i < route.length; ++i) {
    assert.equal(stocks.get(BigInt(route[i - 1])), 5);
    apply("exchange", route[i - 1], route[i]);
  }

  const [home, away] = preparation.contact;
  const input = [stocks.get(BigInt(home)), stocks.get(BigInt(away))];
  assert.deepEqual(input, empty ? [0, 0] : [5, 0]);
  const before = fieldWord();
  const terms = materialTerms(kernel, "exchange", ...input);
  assert.equal(terms.length, 1);
  const outward = apply("exchange", home, away);
  assert.equal(outward.term.amplitudeHalves, 2);
  assert.equal(outward.term.changeThirds, empty ? 0 : 3);
  assert.deepEqual([outward.term.left, outward.term.right], [...input].reverse());
  const after = fieldWord();
  const inward = apply("exchange", home, away);
  assert.equal(inward.term.changeThirds, -outward.term.changeThirds || 0);
  assert.deepEqual(fieldWord(), before);
  assert.deepEqual([inward.term.left, inward.term.right], input);
  return { before, after, input, changeThirds: outward.term.changeThirds };
}

const panels = {};
for (const [name, empty] of [["charged", false], ["empty", true]]) {
  const first = readContact(empty, 0);
  for (const branch of [1, 2, 3]) assert.deepEqual(readContact(empty, branch), first);
  panels[name] = first;
}
console.log(JSON.stringify(panels));

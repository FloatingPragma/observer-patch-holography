// Compare the Python material action with every signed local Collider branch.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

const root = resolve(process.argv[2], "docs/LSS");
const binary = readFileSync(resolve(root, "engine/lss.wasm"));
const modulePath = resolve(root, "electric-field.js");
const hash = (bytes) => createHash("sha256").update(bytes).digest("hex");
const source = JSON.parse(readFileSync(new URL("../agreed_records/receipt.json", import.meta.url), "utf8"));
assert.equal(hash(binary), source.wasm_sha256);
assert.equal(hash(readFileSync(modulePath, "utf8").replaceAll("\r\n", "\n")),
  source.collider_electric_reader_sha256);
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const { ElectricField, materialTerms, rational, showFraction } = await import(pathToFileURL(modulePath));
const expected = JSON.parse(readFileSync(0, "utf8"));
const guard = 1597173357n, mouth = 1597173359n;
let readings = 0;
for (const { operation, left, right, branches } of expected) {
  const native = materialTerms(kernel, operation, left, right);
  assert.equal(native.length, branches.length);
  for (const [k, term] of native.entries()) {
    assert.deepEqual([term.left, term.right, term.changeThirds, term.coin, term.collar,
      term.amplitudeHalves], branches[k]);
    for (const [a, b] of [[guard, mouth], [mouth, guard]]) {
      const field = new ElectricField([[a, b]], [], [[a, b, rational(2, 3)]]);
      const stocks = new Map([[a, left], [b, right]]);
      field.compare(kernel, operation, stocks, a, b, k);
      assert.deepEqual([stocks.get(a), stocks.get(b)], [term.left, term.right]);
      assert.equal(showFraction(field.read(a, b)), showFraction(rational(2 + 3*term.changeThirds, 3)));
      assert.equal(showFraction(field.read(b, a)), showFraction(rational(-2 - 3*term.changeThirds, 3)));
      readings++;
    }
  }
}
assert.equal(expected.length, 98);
assert.equal(readings, 208);
console.log("Verified all 98 signed local columns and 208 oriented branch readings.");

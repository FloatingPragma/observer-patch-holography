// Verify the replay inputs before loading the Janus kernel.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

export function sha() {
  return createHash("sha256");
}

export async function pinned(root) {
  assert(root, "Pass the Janus kernel directory");
  const file = name => pathToFileURL(resolve(root, name));
  for (const [name, hash] of Object.entries({
    "janus.js": "c704656c971ab0d8644de8c73f561490156d547dad3c127a3d780d65a488d690",
    "janus-tables.js": "7504a9cccfa87ec1d8b12d1415e15e4edd4d8c2ddbed47b585fab2fc1fcd00db",
    "sha256.js": "ef4767078c3ed843526094d4fc6799e400c84baeeee7c618ce22ce87ad2e5654",
  })) {
    const data = readFileSync(file(name), "utf8").replaceAll("\r\n", "\n");
    assert.equal(sha().update(data).digest("hex"), hash);
  }
  const {SIDE, OPP} = await import(file("janus-tables.js"));
  return {SIDE, OPP, ...await import(file("janus.js"))};
}

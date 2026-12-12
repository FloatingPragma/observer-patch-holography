import assert from "node:assert/strict";
import {execFileSync} from "node:child_process";

export function colliderRevision(checkout) {
  const head = execFileSync("git", ["-C", checkout, "rev-parse", "HEAD"], {encoding: "utf8"}).trim();
  assert.equal(head, "137ed066329209f82bab318f26ec8f11eb942359", "Unexpected Collider revision");
  return head;
}

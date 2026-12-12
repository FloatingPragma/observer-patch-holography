import assert from "node:assert/strict";
import {execFileSync} from "node:child_process";

export function colliderRevision(checkout) {
  const revision = execFileSync("git", ["-C", checkout, "rev-parse", "HEAD"], {encoding: "utf8"}).trim();
  assert.equal(revision, "dd5ee41355634869899bac67bb2fef242e67c3cf", "Unexpected Collider revision");
  return revision;
}

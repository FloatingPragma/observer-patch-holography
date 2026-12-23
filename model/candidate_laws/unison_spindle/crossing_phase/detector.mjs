// Run the entire Collider settlement with a different final analyser.
import fs from "node:fs";
import path from "node:path";
import {pathToFileURL} from "node:url";

const [ldc,root,...keys] = process.argv.slice(2);
const load = name => import(pathToFileURL(path.join(ldc,name)).href);
const api = await load("tools/unison.mjs");
const {Spindle} = await load("docs/kernel/spindle.js");
const {simulate} = await load("docs/kernel/loom.js");

class Complement extends Spindle {
  read(ask) {
    const saved = this.basis;
    this.basis = saved.map(b => 1-b);
    try {
      return super.read(ask);
    } finally {
      this.basis = saved;
    }
  }
}

for (const token of keys) {
  const [key,repeat] = token.split("@");
  if (!/^L2-\d+$/.test(key) || (repeat !== undefined && !/^\d+$/.test(repeat))) {
    throw Error("invalid booking");
  }
  const handStream = repeat === undefined ? 639 : Number(repeat);
  const dir = path.join(root,repeat ?? "","records",key);
  if (fs.existsSync(dir)) throw Error("occupied "+dir);
  const seed = Number(key.split("-")[1]);
  const result = simulate(2,seed,{exchange:Complement,handStream});
  api.writeRecord(dir,result);
  const {row} = api.deliverAndAudit(api.loadRecord(dir),dir);
  console.log(token,row.writes,row.strict,row.signs);
}

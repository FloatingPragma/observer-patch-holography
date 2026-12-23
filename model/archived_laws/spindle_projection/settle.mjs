import path from "node:path";
import fs from "node:fs";
import {pathToFileURL} from "node:url";

const [ldc,root,run,...keys] = process.argv.slice(2);
if (!["single","matched"].includes(run)) throw Error("select a panel");
const kernel = dir => import(pathToFileURL(path.join(dir,"tools","unison.mjs")).href);
const native = await kernel(ldc);
const projection = await kernel(path.join(root,"projection","overlay"));
const arms = run==="single" ? {projection} : {projection,spindle:native,loom:native};
for (const key of keys) {
  const seed = Number(key.split("-")[1]);
  for (const [arm,api] of Object.entries(arms)) {
    const dir = path.join(root,arm,"records",key);
    if (fs.existsSync(dir)) throw Error("occupied "+dir);
    const law = api.LAWS[arm==="loom" ? "loom" : "spindle"];
    api.writeRecord(dir,law.run(2,seed));
    const {row}=api.deliverAndAudit(api.loadRecord(dir),dir);
    console.log(key,arm,row.writes,row.strict,row.signs);
  }
}

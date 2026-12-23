import path from "node:path";
import {pathToFileURL} from "node:url";
const [root,...keys] = process.argv.slice(2);
const arms = {};
for (const name of ["two","one"]) {
  const script=path.join(root,name,"overlay/tools/unison.mjs");
  arms[name]=await import(pathToFileURL(script).href);
}
for (const key of keys) {
  const seed = Number(key.split("-")[1]);
  for (const [arm,api] of Object.entries(arms)) {
    const dir=path.join(root,arm,"records",key);
    api.writeRecord(dir,api.LAWS.spindle.run(2,seed));
    const {row}=api.deliverAndAudit(api.loadRecord(dir),dir);
    console.log(key,arm,row.writes,row.strict,row.signs);
  }
}

// Exact single-step response of every reported edge to an order arm.
import {readFileSync} from "node:fs";
import {pathToFileURL} from "node:url";
const {SphereField} = await import(pathToFileURL(process.argv[2]));
const tests = JSON.parse(readFileSync(0,"utf8"));
console.log(JSON.stringify(tests.map(({left,right,corners,arms}) => {
  return arms.map(v => {
    const f = new SphereField({left,right,corners,faces:corners.length})
      .load(v.map(n=>({n:BigInt(n),d:1n})));
    f.step();
    return v.map((_,i)=>{const y=f.seam(i);return y.n+"/"+y.d;});
  });
})));

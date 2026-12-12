// Compare only the two faces with known dependencies through count three.
import {readFileSync} from "node:fs";
import {pathToFileURL} from "node:url";
const {SphereField}=await import(pathToFileURL(process.argv[2]));
const data=JSON.parse(readFileSync(0,"utf8"));
console.log(JSON.stringify(data.map(({left,right,corners,source,f,g})=>{
  const pulse=new SphereField({left,right,corners,faces:corners.length})
    .load(source.map(n=>({n:BigInt(n),d:1n})));
  return [1,2,3].map(()=>{
    pulse.step();
    return [f,g].map(i=>{
      const a=pulse.face(i);
      return a.n+"/"+a.d;
    });
  });
})));

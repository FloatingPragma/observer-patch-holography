// Separate the two appointments on the exact Collider field.
import {readFileSync} from "node:fs";
import {pathToFileURL} from "node:url";
const {SphereField} = await import(pathToFileURL(process.argv[2]));
const {left,right,corners,taps,arms,trials} = JSON.parse(readFileSync(0,"utf8"));
const a0=taps.findIndex(t=>t[0]===1360241596 && t[1]===0 && t[3]===1360241590);
if (a0<0) throw Error("Missing A0");
const results=trials.map(({write,trips:[m,n]})=>{
  const [num,den="1"]=write.split("/");
  const field=new SphereField({left,right,corners,faces:corners.length});
  const sample=i=>{const x=field.seam(i);return x.n+"/"+x.d;};
  field.kickSeam(6,{n:BigInt(num),d:BigInt(den)});
  field.step();
  const earlier=sample(23);
  arms[0].forEach((v,i)=>{
    const y=m*v+n*arms[1][i];
    if(y) field.kickSeam(i,{n:BigInt(y),d:1n});
  });
  field.step();
  return [earlier,sample(23),sample(37),sample(a0)];
});
console.log(JSON.stringify(results));

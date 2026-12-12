// Check the ten field intervals and all kicks for a particular pair.
// The field coordinates verify the visibility bound. Neither pointer
// uses them to select an operation.
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
const {SphereField} = await import(pathToFileURL(process.argv[2]));
const {left,right,corners,E,B,pulses}=JSON.parse(readFileSync(0,'utf8'));
const rational=x=>({n:BigInt(x),d:100000000000n});
const field=new SphereField({left,right,corners,faces:corners.length})
  .load(E.map(rational),B.map(rational));
for(let t=0;t<=10;t++){
  for(const [j,x] of pulses[t].entries()) if(x)field.kickSeam(j,{n:BigInt(x),d:1n});
  if(t<10) field.step();
}
let z=0n;
for(const [i,x] of field.E.entries())
  z+=6n*x*x-2n*x*(field.b[left[i]]-field.b[right[i]]);
for(const [i,y] of field.b.entries()) z+=BigInt(corners[i])*y*y;
process.stdout.write(String(z)+'/'+String(6n*field.den*field.den));

// The public exact electric instrument accepts arbitrary rational openings.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
const {engine,edges,faces,cases}=JSON.parse(readFileSync(0,'utf8'));
const {ElectricField,rational}=await import(pathToFileURL(engine));
const traces={};
for(const [key,{denominator,numerators,steps}] of Object.entries(cases)){
  const den=BigInt(denominator);
  const initial=edges.map(([x,y],j)=>[x,y,rational(numerators[j],den)]);
  const field=new ElectricField(edges,faces,initial);
  const rows=[];
  for(let k=0;k<=steps;k++){
    const s=den*9n**BigInt(k);
    rows.push(edges.map(([x,y])=>{
      const a=field.read(x,y), b=field.read(y,x);
      assert.equal(a.n*b.d,-b.n*a.d);
      assert.equal(a.n*s%a.d,0n);
      return String(a.n*s/a.d);
    }));
    if(key!=='frozen' && k<steps)field.step();
  }
  traces[key]=rows;
}
process.stdout.write(JSON.stringify(traces));

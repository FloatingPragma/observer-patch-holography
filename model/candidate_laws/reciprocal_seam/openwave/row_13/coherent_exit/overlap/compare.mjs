// Independent implementation of the clock response to a signed exchange impulse.
// E and b are audit variables, never inputs to the charge or pointer detector.
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
const {chartFromWiring, SphereField} = await import(pathToFileURL(process.argv[2]));
const {peers, back, enrolled, edges, pulse} = JSON.parse(readFileSync(0,'utf8'));
const chart = chartFromWiring({owners:80, peers, back, enrolled});
const indices = edges.map(([a,b]) => chart.seamOfDart[3*a+peers.slice(3*a,3*a+3).indexOf(b)]);
if (new Set(indices).size !== 105 || indices.includes(-1)) throw Error('chart mismatch');
const field = new SphereField(chart);
for (const [j,d] of pulse) field.kickSeam(indices[j], {n:BigInt(d),d:1n});
const out = {};
for (let t=0;t<=37;t++) {
  if (t>0) field.step();
  if ([0,1,2,11,37].includes(t)) {
    out[t] = indices.map(j =>
      String(6n*field.E[j]-field.b[chart.left[j]]+field.b[chart.right[j]])+'/'+String(6n*field.den));
  }
}
process.stdout.write(JSON.stringify(out));

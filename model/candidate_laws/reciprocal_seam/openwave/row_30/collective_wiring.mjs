// Live acquisition uses the registered player archive. --camera supplies a
// previously decoded aperture from that reader. --verify compares both.
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';

const manifest=readFileSync(new URL('../../runs/level202-r7904/manifest.json',import.meta.url));
const sha=data=>createHash('sha256').update(data).digest('hex');
assert.equal(sha(manifest),'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac');
const cameraArg=process.argv.indexOf('--camera');
const center=1557806886;
const camera=cameraArg===-1
  ? await (await import('../../../../../../large-defect-collider/docs/LSS/player-archive-camera.js')).archiveCamera(
      'level202-r7904',center,{radius:8,signal:AbortSignal.timeout(45000)})
  : JSON.parse(readFileSync(process.argv[cameraArg+1]));
assert.equal(camera.clippedOwners,0);
assert.equal(camera.center,center);
assert.equal(camera.run,'level202-r7904');
const faces=[
  [1557806148,1557806151,1557806150,1557806857,1557806859,1557806856],
  [1557806148,1557806856,1557806904,1557806884,1557806168,1557806192],
  [1557806168,1557806884,1557806887,1557806886,1557806169,1557806171],
];
const cells=new Map(camera.cells.map(c=>[c.offset,c]));
const wiring=new Map();
for (const f of faces) for (let i=0;i<f.length;i++){
  const p=f[i],q=f[(i+1)%f.length],a=Math.min(p,q),b=Math.max(p,q);
  const g=camera.gateways.find(g=>g.a===a&&g.b===b&&g.rank!==null);
  assert(g);
  wiring.set(a+'_'+b,g);
}
const source=wiring.get('1557806150_1557806151');
assert.deepEqual([source.rank,source.receipts,source.outward],[49,[24,18],-3]);
assert.deepEqual([cells.get(source.a).electric[6],cells.get(source.b).electric[6]],[-3,0]);
assert.deepEqual([cells.get(source.a).electric[7],cells.get(source.b).electric[7]],[-128,-128]);
const result={run:camera.run,center,radius:8,manifestSHA256:sha(manifest),
  source,faces,edges:[...wiring.values()],owners:camera.cells.length,pairedGateways:camera.gateways.length};
if(process.argv.includes('--verify')){
  assert.deepEqual(result,JSON.parse(readFileSync(new URL('collective-wiring.json',import.meta.url))));
  console.log('Authenticated 16 reciprocal links, three six-edge faces and the rank-49 birth.');
}else console.log(JSON.stringify(result,null,2));

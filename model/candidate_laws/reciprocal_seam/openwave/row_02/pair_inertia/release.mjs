/** Fresh matched wavepacket releases on the collider's commissioned homogeneous exchange. */
import {createCipheriv, createHash} from 'node:crypto';
import {readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';
import {gzipSync, gunzipSync} from 'node:zlib';

const [checkout, flag] = process.argv.slice(2);
if (!checkout || process.argv.length > 4 || (flag && flag !== '--write')) {
  throw Error('Usage: node release.mjs COLLIDER_CHECKOUT [--write]');
}
const lab = join(checkout, 'docs', 'LSS');
const digest = value => createHash('sha256').update(value).digest('hex');
const routes = (await readFile(join(lab, 'data/colour-routes.json'), 'utf8')).replaceAll('\r\n', '\n');
const wasm = await readFile(join(lab, 'engine/exchange.wasm'));
if (digest(routes) !== '27e0be495d0a889398fd740d5c5cf228dbf723b18070ceda8d9701b7f765b0e4' ||
    digest(wasm) !== '5f8f8c1d1b2c2270445c042c6b9a33fceb6eca9a448b595edb7bdf54fa37db36') {
  throw Error('Collider route or exchange kernel differs');
}
const api = (await WebAssembly.instantiate(wasm)).instance.exports;
const shots = 32768, cuts = [0, 2, 6], pulses = [-2, -1, 0, 1, 2];
function require(ok, message) { if (!ok) throw Error(message); }

// Each address has its own full AES key. Never reuse a key/counter domain
// for two banks whose simulated draws enter a single seam sum.
const bankKeys = new Set();
const zeroBlock = Buffer.alloc(shots*4);
function draws(key) {
  const bank = createHash('sha256').update(key).digest();
  const id = bank.toString('hex');
  require(!bankKeys.has(id), 'Repeated sample bank');
  bankKeys.add(id);
  const stream = createCipheriv('aes-256-ctr',bank,Buffer.alloc(16)).update(zeroBlock);
  let index = 0;
  return () => {
    const word = stream.readUInt32LE(index);
    index += 4;
    return word/4294967296;
  };
}
function count(probability, key) {
  require(probability >= -1e-12 && probability <= 1+1e-12, 'Invalid binary pointer');
  const next = draws(key);
  let total = 0;
  for (let i=0; i<shots; i++) total += next() < probability;
  return total;
}
function histogram(probabilities, key) {
  let sum = 0;
  const cdf = probabilities.map(p => sum += p);
  require(Math.abs(sum-1) < 1e-10, 'Incomplete position law');
  const next = draws(key), hist = probabilities.map(() => 0);
  for (let i=0; i<shots; i++) {
    const u = next()*sum;
    let left=0, right=cdf.length-1;
    while (left < right) {
      const mid = Math.floor((left+right)/2);
      if (u < cdf[mid]) right=mid;
      else left=mid+1;
    }
    hist[left]++;
  }
  return hist;
}

function launch(n, q, mode) {
  require(api.exchange_init(n,q,n), 'Cannot initialize exchange');
  for (let j=0; j<n; j++) require(api.exchange_edge(j,(j+1)%n), 'Invalid cycle');
  require(api.exchange_launch(0,mode,1,0), 'Adjacent or single plane preparation failed');
}
function components() {
  return Array.from({length:api.exchange_basis_count()}, (_,i) =>
    [api.exchange_component(i,0),api.exchange_component(i,1)]);
}
function propagate(n, q, mode, pointers, key) {
  launch(n,q,mode);
  // A local phase per occupied port maps the initial plane mode to this launch,
  // up to a common phase. The packet below combines launches with one phase convention.
  if (pointers) {
    pointers.translation = [0,1].map(s => count((1+api.exchange_translation(s))/2,key+'/translation/'+s));
    pointers.seams = Array.from({length:n}, (_,j) => count(api.exchange_meter(j,0),key+'/energy/'+j));
  }
  const snapshots = [];
  let elapsed=0;
  for (const cut of cuts) {
    while (elapsed < cut) {
      require(api.exchange_step(.25),'Exchange step failed');
      elapsed += .25;
    }
    require(Math.abs(api.exchange_norm()-1)<1e-10, 'Released state lost norm');
    snapshots.push(components());
  }
  return snapshots;
}
function positionLaw(states, cut, coherent) {
  const [a,b,c] = states.map(s => s[cut]);
  return a.map(([ar,ai],i) => {
    const [br,bi]=b[i], [cr,ci]=c[i];
    if (coherent) return ((ar+2*br+cr)**2+(ai+2*bi+ci)**2)/6;
    return (ar**2+ai**2+4*(br**2+bi**2)+cr**2+ci**2)/6;
  });
}
function packetSeams(states, cut, masks, n, key) {
  const index = new Map(masks.map((mask,i) => [mask,i]));
  const ket = masks.map((_,i) => [0,1].map(s =>
    (states[0][cut][i][s] + 2*states[1][cut][i][s] + states[2][cut][i][s])/Math.sqrt(6)));
  return Array.from({length:n}, (_,a) => {
    const b=(a+1)%n, swap=2**a+2**b;
    let antisymmetric=0;
    for (const [i,mask] of masks.entries()) {
      if ((mask & 2**a) && !(mask & 2**b)) {
        const [re,im]=ket[index.get(mask ^ swap)];
        antisymmetric += ((ket[i][0]-re)**2+(ket[i][1]-im)**2)/2;
      }
    }
    return count(antisymmetric,key+'/packet-energy/'+cut+'/'+a);
  });
}
const trials = [];
for (const {board, fixture, length:n} of JSON.parse(routes).routes) {
  for (const pulse of pulses) for (const q of [1,2]) {
    const carrier = (q===2 ? n/2 : 0) + 2*pulse;
    const key=[board,fixture,n,pulse,q].join('/');
    const plane={}, launches=[-1,0,1].map(offset =>
      propagate(n,q,carrier+offset,offset===0?plane:null,key));
    // Kernel mask order increases with its binary occupation word.
    const masks = Array.from({length:api.exchange_basis_count()}, (_,i)=>api.exchange_basis_mask(i));
    require(masks.every((v,i)=>i===0 || masks[i-1]<v),'Unexpected ordering of detector outcomes');
    const words = cuts.map((_,t) => histogram(positionLaw(launches,t,true),key+'/coherent/'+t));
    const mixture = histogram(positionLaw(launches,cuts.length-1,false),key+'/mixture');
    const packetEnergy = [0,cuts.length-1].map(t=>packetSeams(launches,t,masks,n,key));
    trials.push({board,fixture,n,pulse,q,...plane,words,mixture,packetEnergy});
  }
}
const data=Buffer.from(JSON.stringify({version:1,shots,cuts,pulses,trials})+'\n');
const target=new URL('./release-counts.json.gz',import.meta.url);
if (flag==='--write') await writeFile(target,gzipSync(data,{level:9}));
else require(data.equals(gunzipSync(await readFile(target))),'Position or pointer counts differ');
console.log(trials.length+' preparations reproduced');

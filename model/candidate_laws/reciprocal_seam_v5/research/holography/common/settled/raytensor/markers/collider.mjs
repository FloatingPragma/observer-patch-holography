// Run the existing v5 release on sharp two-marker launches. Cache the
// Collider's one-contact answers. Check each resulting word and all fields.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {join} from 'node:path';

function source(file,hash) {
  const x=readFileSync(join(process.argv[2],'docs/LSS',file),'utf8').replaceAll('\r\n','\n');
  assert.equal(createHash('sha256').update(x).digest('hex'),hash);
  return x;
}
const url=text=>'data:text/javascript;base64,'+Buffer.from(text).toString('base64');
const kernel=source('v5-kernel.js',
  '721d01a37db42cea1152741f27a328f88c7f370b8e8f1b8473de0b1f08045018');
const release=source('v5-release.js',
  'ea17eda7da716e9a383d2326124a7a6cedfd5a34d06b367a7205f5b6bd11bc68');
const {input,free}=await import(url(
  release.replace("'./v5-kernel.js'",JSON.stringify(url(kernel)))+'\nexport {input,free};\n'));
const {edges,plans,stops,readers,check,meters}=JSON.parse(readFileSync(0,'utf8'));
const n=edges.length+1;
const coords=[];
for(let i=0;i<n;i++) for(let j=0;j<n;j++) if(i!==j) coords.push([i,j]);
const core=coords.flatMap(([i,j],k)=>i<8 && j<8?[k]:[]);
const position=(x,y)=>x*(n-1)+y-(y>x?1:0);
const vector=()=>new Float64Array(2*coords.length);
const norm=v=>v.reduce((r,x)=>r+x*x,0);
function overlap(a,b) {
  let x=0,y=0;
  for(let i=0;i<a.length;i+=2) {
    x+=a[i]*b[i]+a[i+1]*b[i+1];
    y+=a[i]*b[i+1]-a[i+1]*b[i];
  }
  return x*x+y*y;
}
function instrument(field) {
  const states=coords.map(([i,j])=>{
    const word=Array(n).fill(1),fields=Array(n-1).fill(field);
    word[i]=5;
    word[j]=2;
    for(let k=i;k!==0;) {
      const link=edges.findIndex(e=>e[1]===k);
      fields[link]+=4;
      k=edges[link][0];
    }
    return input(word,fields);
  });
  const gates=edges.map((edge,k)=>states.map(t=>free([t],edge,k).map(s=>{
    const u=position(s.word.indexOf(5),s.word.indexOf(2));
    assert.deepEqual(s.word,states[u].word);
    assert.deepEqual(s.fields,states[u].fields);
    return [2*u,...s.z];
  })));
  function move(v,k,alsoPaid=[]) {
    const out=vector();
    for(let a=0;a<coords.length;a++) {
      let x=v[2*a],y=v[2*a+1];
      if(x===0 && y===0) continue;
      if(alsoPaid.length) {
        const f=states[a].fields;
        const t=alsoPaid.reduce((s,j)=>s+f[j]*f[j],0)/108;
        const c=Math.cos(t),d=Math.sin(t);
        [x,y]=[c*x-d*y,d*x+c*y];
      }
      for(const [j,c,d] of gates[k][a]) {
        out[j]+=x*c-y*d;
        out[j+1]+=x*d+y*c;
      }
    }
    return out;
  }
  function matching(v,group) {
    // Distinct active edges have commuting local electric and exchange terms.
    // Charge spectators once on the first visit and active prices on their own visit.
    for(let r=0;r<group.length;r++) {
      const k=group[r];
      const omit=r===0?group.slice(1):edges.map((_,j)=>j).filter(j=>j!==k);
      v=move(v,k,omit);
    }
    return v;
  }
  function run(v,plan,trace) {
    for(const [k,power] of plan) {
      if(power===0) {
        for(let a=0;a<coords.length;a++)
          if(states[a].word[k]!==1) v[2*a]=v[2*a+1]=0;
        if(trace) trace.push(norm(v));
      } else {
        for(let h=0;h<power;h++) v=move(v,k);
      }
    }
    return v;
  }
  const sources={},costs={};
  for(const [key,plan] of Object.entries(plans)) {
    const v=vector();
    v[2*position(0,1)]=1;
    costs[key]=[];
    sources[key]=run(v,plan,costs[key]);
  }
  if(meters) return prices(sources,states);
  function result(v,which) {
    const probs=core.map(a=>v[2*a]**2+v[2*a+1]**2);
    const hits=which.map(name=>overlap(sources[name],v));
    return {probs,hits};
  }
  const rows={};
  for(const [key,{start,layers,count,extra,full}] of Object.entries(stops)) {
    let v=sources[start].slice();
    for(let n=0;n<count;n++) for(const group of layers) v=matching(v,group);
    if(extra) v=move(v,5);
    // At a different field the three-visit inverse need not work.
    const which=field!==-2?[]:full?readers:readers.slice(0,3);
    const row=result(v,which);
    assert.ok(Math.abs(row.probs.reduce((x,y)=>x+y)-norm(sources[start]))<1e-10);
    if(check.includes(key) && field===-2) {
      // Direct reciprocal experiment with every intermediate helper question.
      for(const [idx,name] of which.entries()) {
        const reverse=plans[name].toReversed().map(([j,m])=>[j,(4-m)%4]);
        const end=run(v.slice(),reverse);
        assert.ok(Math.abs(row.hits[idx]-end[0]**2-end[1]**2)<1e-12);
      }
    }
    rows[key]=row;
  }
  return {costs,rows};
}

// Two further tests on independent, successfully prepared copies. For the
// sign query the helper sites are the first two leaves in the setup. For
// the fringe use H,Y (linked to T) instead, with TH exchange held off.
function prices(sources,states) {
  const wt=t=>t.z[0]**2+t.z[1]**2;
  const total=v=>v.reduce((a,t)=>a+wt(t),0);
  const tree=[...edges.slice(0,7),[7,8],[8,9]];
  const atY=v=>total(v.filter(t=>t.word[9]===1));
  const pulse=v=>free(v,tree[8],8);
  function hold(v,group) {
    for (const k of group) v=free(v,tree[k],k);
    // All source prices stay constant on this sector and HY never
    // changes during a hold. Count the electric phase once per matching.
    return v.map(t=>{
      const a=(group.length-1)*t.fields.reduce((s,x)=>s+x*x,0)/108;
      const [x,y]=t.z,c=Math.cos(a),s=Math.sin(a);
      return {...t,z:[x*c-y*s,x*s+y*c]};
    });
  }
  const out={};
  for(const [name,v] of Object.entries(sources)) {
    function initial(pair,tail) {
      return core.map(k=>input([...states[k].word.slice(0,8),...pair],
        [...states[k].fields.slice(0,7),...tail],[v[2*k],v[2*k+1]]))
        .filter(t=>wt(t)>0);
    }
    const first=pulse(initial([1,4],[-2,0]));
    const marks={pulse:atY(first),zero:atY(pulse(first)),
      copied:atY(pulse(first.map(t=>({...t,tape:[t.word[9]]}))))};
    const odd={};
    for(const [tag,layers] of Object.entries(meters.paths)) {
      let hand=first;
      let arrivals=initial([3,3],[-2,-2]);
      odd[tag]=[];
      for(const group of layers) {
        for(const k of group) {
          let probe=arrivals;
          for(const [j,m] of meters.tests[k])
            for(let u=0;u<m;u++) probe=free(probe,edges[j],j);
          odd[tag].push(total(probe.filter(t=>t.word[8]===3 && t.word[9]===3)));
        }
        for(const k of group) arrivals=free(arrivals,edges[k],k);
        hand=hold(hand,group);
      }
      assert.ok(Math.abs(total(arrivals)-norm(v))<1e-12);
      assert.ok(Math.abs(total(hand)-norm(v))<1e-12);
      marks[tag]=atY(pulse(hand));
    }
    out[name]={accepted:norm(v),odd,marks};
  }
  return out;
}

console.log(JSON.stringify(meters?instrument(-2):{balanced:instrument(-2),detuned:instrument(-1)}));

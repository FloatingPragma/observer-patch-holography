// A compares the two source seams after all closing writes on both schedules.
import assert from 'node:assert/strict';
import {chart,sites,SphereField,ElectricField,materialTerms,r,show,kernel} from './apparatus.mjs';
const [a,h,b]=sites.map(BigInt);
const links=[[a,h],[a,b]];
const sub=(x,y)=>r(x.n*y.d-y.n*x.d,x.d*y.d);
const neg=x=>r(-x.n,x.d);
const plus=(x,y)=>sub(x,neg(y));
const strict=materialTerms(kernel,'repair',6,0);

function native(early, op, branch, wait, background) {
  const wave=new SphereField(chart);
  if(background) wave.kickSeam(0,r(5,7)).kickSeam(1,r(13,5)).kickFace(0,r(4,5));
  const ledger=new ElectricField(links);
  const bank=new Map([[a,6],[h,0],[b,0]]);
  let weight=1;
  function service(i,kind,j=0) {
    const [u,v]=links[i];
    ledger.write(u,v,wave.seam(i));
    const result=ledger.compare(kernel,kind,bank,u,v,j);
    assert.deepEqual(result.peer,neg(result.outward));
    wave.kickSeam(i,r(result.term.changeThirds));
    assert.deepEqual(wave.seam(i),result.outward);
    weight*=result.term.amplitudeHalves**2/4;
    return result.term.changeThirds;
  }
  const x=service(0,early?op:'withhold',early?branch:0);
  const y=service(1,'exchange');
  for(let n=0;n<wait;n++) wave.step();
  const z=service(1,'exchange');
  const w=service(0,early?'withhold':op,early?0:branch);
  return {writes:[x,y,z,w],final:[...bank.values()],weight,reading:links.map((_,i)=>{
    ledger.write(a,links[i][1],wave.seam(i));
    assert.deepEqual(ledger.read(links[i][1],a),neg(wave.seam(i)));
    return wave.seam(i);
  })};
}

function pair(op,j) {
  let prev=r(0);
  return [0,1,2].map(wait=>{
    const compare=opening=>{
      const x=native(true,op,j,wait,opening);
      const y=native(false,op,j,wait,opening);
      assert.deepEqual(x.final,y.final);
      assert.equal(x.weight,y.weight);
      const d=sub(sub(x.reading[0],x.reading[1]),sub(y.reading[0],y.reading[1]));
      return {x,y,d};
    };
    const {x,y,d}=compare(false);
    assert.deepEqual(compare(true).d,d);
    const local=show(plus(d,prev));
    prev=d;
    return {wait,early:x.reading.map(show),late:y.reading.map(show),difference:show(d),
      consecutive:local,final:x.final,weight:x.weight,earlyWrites:x.writes,lateWrites:y.writes};
  });
}

// Only comparison writes below. Move x toward H early or after the same trip to B.
function control(x) {
  let prev=r(0);
  const local=[0,1,2].map(n=>{
    const wave=new SphereField(chart).kickSeam(0,x).kickSeam(1,neg(x));
    for(let j=0;j<n;j++) wave.step();
    wave.kickSeam(0,neg(x)).kickSeam(1,x);
    const d=sub(wave.seam(0),wave.seam(1));
    const sum=plus(d,prev);
    prev=d;
    return show(sum);
  });
  return {toH:show(x),local};
}
console.log(JSON.stringify({parent:pair('exchange',0),
  orders:strict.map((t,i)=>({coin:t.coin,readings:pair('repair',i)})),
  controls:[r(3,2),r(3,4),r(9,4),r(-3,2),r(9,2)].map(control)}));

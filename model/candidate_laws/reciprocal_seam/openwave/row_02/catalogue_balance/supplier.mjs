// Same donor, route and return. Only the order of the strict write changes.
// The middle probe runs on a disposable calibration copy, never on the echo.
import assert from 'node:assert/strict';

export function supplier({kernel, chart, links, materialTerms, ElectricField, SphereField,
                          probe, rational, showFraction}) {
  const [[a,h], [,b], [,c]] = links;
  const branches = materialTerms(kernel, 'repair', 6, 0);
  function run(early, j, wait) {
    const stocks = new Map([[a,6],[h,0],[b,0],[c,0]]);
    const field = new ElectricField(links);
    const wave = new SphereField(chart);
    let amplitude = 1;
    function book(i, op, branch=0) {
      const [x,y] = links[i];
      field.write(x,y,wave.seam(i));
      const result = field.compare(kernel,op,stocks,x,y,branch);
      assert.equal(result.outward.n,-result.peer.n);
      wave.kickSeam(i,rational(result.term.changeThirds));
      assert.deepEqual(wave.seam(i),result.outward);
      amplitude *= result.term.amplitudeHalves/2;
      return result.term.changeThirds;
    }
    const open = early ? book(0,'repair',j) : book(0,'withhold');
    const outward = book(1,'exchange');
    const held = [...stocks.values()];
    const calibration = probe(stocks,b,c);
    assert.deepEqual([...stocks.values()],held);
    const launch = wave.clone();
    if (wait) wave.step(rational(1,3));
    const beforeReturn = wave.clone();
    const inward = book(1,'exchange');
    const close = early ? book(0,'withhold') : book(0,'repair',j);
    const taps = [3,4,5,6].map(i=>showFraction(wave.seam(i)));
    const residual = [0,1].map(i=>showFraction(wave.seam(i)));
    const history = [launch,beforeReturn,wave];
    return {history, final:[...stocks.values()], amplitude, report:{
      held, guard:calibration===null?'split':'quiet', probeThirds:calibration,
      transfers:[open,outward,inward,close], taps, residual
    }};
  }

  const records = [];
  for (const wait of [0,1]) {
    for (const [j,branch] of branches.entries()) {
      const e = run(true,j,wait), l = run(false,j,wait);
      assert.equal(e.amplitude,l.amplitude);
      assert.deepEqual(e.final,l.final);
      const same = e.history.map((x,i)=>x.equals(l.history[i]));
      records.push({wait, coin:branch.coin, atA:e.final[0], atH:e.final[1],
        weight:e.amplitude**2, early:e.report, late:l.report, same});
    }
    const slice = records.filter(r=>r.wait===wait);
    assert.equal(slice.reduce((s,r)=>s+r.weight,0),1);
  }
  return records;
}

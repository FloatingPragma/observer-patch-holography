"""Make a local replay of the five certified listeners from their deliveries."""
from pathlib import Path
import sys
import json
import numpy as np

from . import polarity_region as region, polarity_support as support
from .polarity_forecast import prior, compare


def panels():
    result = []
    for key in support.CASES:
        R = region.Region(key.split('/')[0])
        row = R.row(support.listener(key),True)
        f = row['faces']
        base = prior(R.d)[f]
        b = base[:,0]+1j*base[:,1]
        table = np.array(row['table'])
        n,w = table[:,:3],table[:,3].astype(float)
        y = R.d.doublet[2,f]
        actual = np.array(row['actual'])
        score = compare(n,w,actual,base,y)
        mid = w@(b*np.exp(-1j*n/6))/sum(w)
        fixed = b*np.exp(-1j*actual/6)
        def xy(a):
            return np.stack([a.real,a.imag],axis=1).tolist()
        result.append(dict(key=R.d.key,home=row['home'],faces=f,table=row['table'],
                           actual=row['actual'],mean=xy(mid),resolved=xy(fixed),observed=xy(y),
                           energy=row['energy'],k=row['geometry']['value'],score=score['loop']))
    return result


PAGE = """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Three reports at home · Loom</title>
<style>
*{box-sizing:border-box}body{margin:auto;max-width:980px;padding:4vw 5vw 48px;color:#172e39;background:#f5f4ee;font:16px/1.52 system-ui}
h1,h2,p{margin:0 0 12px}h1{font:normal clamp(34px,5vw,53px)/1.13 Georgia}
small{letter-spacing:.12em;text-transform:uppercase;font-weight:650;color:#16635d}
header{border-top:4px solid #18655f;padding-top:15px}
p{max-width:76ch}button,select{padding:10px 12px;border:1px solid #12625a;border-radius:5px;background:white;color:#164c48;font:inherit}
button{background:#12625a;color:white;cursor:pointer}nav{display:flex;align-items:center;gap:12px;flex-wrap:wrap;margin:18px 0}
#plots{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:12px}
article,section{background:white;border:1px solid #ddded7;border-radius:8px;padding:16px}
section{margin-top:16px}h2{font-size:19px}svg{width:100%;max-width:250px;margin:auto;display:block}
.num{font:14px/1.6 ui-monospace,monospace;font-variant-numeric:tabular-nums}
#status{min-height:30px;color:#9d431e;font-weight:650}
#hist{display:grid;gap:3px;max-height:262px;overflow:auto}
.row{display:grid;grid-template-columns:96px 1fr 67px;align-items:center;gap:6px;padding:2px}
.hit{background:#ffe2ce}i{display:block;height:10px;background:#287b77}
footer{font-size:14px;margin-top:16px}strong{color:#12625a}b{color:#ad451f}
@media(max-width:650px){#plots{grid-template-columns:1fr}body{padding:20px 4vw}nav{gap:8px}}
</style>
<header><small>Unison Loom &nbsp; / &nbsp; Settled journals</small>
<h1>Three reports at home</h1>
<p>Use the first preparation and the local comparisons from write 2 to predict three loop readings at write 3. The preparation is calibrated from the final delivery. Each write belongs to its home clock.</p></header>
<nav><label>Listener <select id="key"></select></label><button id="show">Reveal write 3</button></nav>
<p>The <strong>green dot</strong> gives the predicted mean and the circle gives one detector standard deviation along each axis. The <b>orange cross</b> marks the received reading. Each plot shows the real and imaginary parts on the same scale from −7 to 7.</p>
<div id="plots"></div><section aria-live="polite"><h2>Which three circulations did the repairs give?</h2>
<p id="status"></p><div id="hist" class="num"></div><p id="result"></p></section>
<section><h2>What changes with disclosure?</h2><p id="geometry"></p>
<p>After the neighbouring copies resolve the gains, the same readings have a single phase prediction. The uncertainty in transfer energy and the statistical curvature both vanish in that conditional description. The transfers themselves are unchanged.</p>
<p>Curvature here compares nearby detector settings at zero mean. It describes how easy the settings are to distinguish. Establishing gravitational curvature needs a separate comparison with clocks and distances.</p></section>
<footer>Each plot counts a shared trace once. Receivers 0 and 79 or 319 agree on the delivery. The local comparison omits hand and electric reports. Five listeners were selected to check the geometry, including both signs on one settlement.</footer>
<script>
const rows=PAYLOAD,el=id=>document.getElementById(id),fmt=a=>a.map(x=>x.toFixed(2)).join(', ');
rows.forEach((r,i)=>el('key').add(new Option(r.key+' · Home '+r.home,i)));
let shown=false;
function paint(){
const r=rows[+el('key').value];
el('show').textContent=shown?'Hide readings':'Reveal write 3';
el('plots').innerHTML=r.faces.map((f,i)=>{
const [a,b]=r.mean[i],[x,y]=r.observed[i],t=10*x+70,v=70-10*y;
return `<article><small>Corner ${f}</small>
<svg viewBox="0 0 140 140" role="img" aria-label="Complex trace at corner ${f}">
<path d="M0 70H140M70 0V140" stroke="#c8cfcd" stroke-width=".7"/>
<circle cx="${70+10*a}" cy="${70-10*b}" r="17.3205" stroke="#46978b" fill="#e0f4ee" fill-opacity=".6"/>
<circle cx="${70+10*a}" cy="${70-10*b}" r="2.5" fill="#12625a"/>
${shown?`<path d="M${t-3} ${v-3}l6 6m-6 0l6 -6" stroke="#bd501c" stroke-width="2"/>`:''}</svg>
<div class="num"><strong>Mean ${fmt(r.mean[i])}</strong><br><b>${shown?'Read '+fmt(r.observed[i]):'Hidden'}</b><br>${shown?'With gains '+fmt(r.resolved[i]):'Gains withheld'}</div></article>`}).join('');
let n=r.table.reduce((a,q)=>a+q[3],0);
el('status').textContent=shown?'Recorded · '+r.actual.join(', '):r.table.length+' possible triples';
el('hist').innerHTML=r.table.slice().sort((a,b)=>b[3]-a[3]).map(q=>{
let p=100*q[3]/n,hit=shown&&q.slice(0,3).join()==r.actual.join();
return `<div class="row ${hit?'hit':''}"><span>${q.slice(0,3).join(', ')}</span><i style="width:${p}%"></i>${p.toFixed(2)}%</div>`}).join('');
el('result').textContent=shown?'Log score advantage over independent loops with identical individual forecasts · '+r.score.toPrecision(4)+' nats.':'Bar length gives the probability before reading the three traces.';
el('geometry').textContent='Conditional kinetic spread '+r.energy+' in the chosen kinetic units. Sum of statistical sectional curvatures '+(r.k?r.k.toExponential(4):'0')+'.';
}
el('key').onchange=()=>{shown=false;paint()};el('show').onclick=()=>{shown=!shown;paint()};paint()
</script></html>"""


if __name__=='__main__':
    Path(sys.argv[1]).write_text(PAGE.replace('PAYLOAD',json.dumps(panels(),allow_nan=False)))

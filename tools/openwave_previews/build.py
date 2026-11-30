"""Build two offline observer-record previews from the exact submission packets."""
from pathlib import Path
from hashlib import sha256
import json

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'model/candidate_laws/mamenas_visser/openwave/review_packets'
COMMIT='90ac4204bdada0145c3ace0bc8599ff4e0d5845b'


def read(packet,path):
    p=packet/path
    return json.loads(p.read_text()),{'path':path,'sha256':sha256(p.read_bytes()).hexdigest()}


def lossless(value):
    if isinstance(value,dict):return {k:lossless(v) for k,v in value.items()}
    if isinstance(value,list):return [lossless(v) for v in value]
    if isinstance(value,int) and abs(value)>2**53-1:return str(value)
    return value


CSS='''
:root{color-scheme:light;--ink:#172d35;--muted:#526772;--accent:#086f6c;--pale:#e6f3ef;--line:#d8e2e3;--paper:#fff;--bg:#f3f6f5;--warn:#835300}*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 system-ui,-apple-system,Segoe UI,sans-serif}header{background:#12363d;color:#fff;padding:38px max(24px,calc((100vw - 1120px)/2)) 32px}.eyebrow{font-size:12px;letter-spacing:.14em;text-transform:uppercase;color:#b7dcd7}h1{font-size:clamp(29px,4vw,43px);line-height:1.15;letter-spacing:-.035em;margin:14px 0 15px;max-width:900px}header p{max-width:850px;color:#d8e8e6;margin:0}.tag{display:inline-block;border:1px solid #5e8c8d;border-radius:20px;padding:4px 10px;font:11px/1.5 ui-monospace,monospace;margin-left:12px;letter-spacing:.03em}main{max-width:1168px;margin:auto;padding:26px 24px 60px}.mantra{font-size:12px;letter-spacing:.045em;font-weight:700;color:var(--accent);border-left:3px solid var(--accent);padding:8px 14px;margin:0 0 24px}.card{background:var(--paper);border:1px solid var(--line);border-radius:14px;padding:22px;margin:0 0 20px;box-shadow:0 2px 5px #16353d05}.card h2{font-size:20px;margin:0 0 8px;letter-spacing:-.015em}h3{font-size:15px;margin:14px 0 8px}p{margin:7px 0 14px}.small,.muted{font-size:13px;color:var(--muted)}.notice{padding:12px 15px;border-radius:8px;background:var(--pale);font-size:13px;color:#235650}.controls{display:flex;align-items:end;gap:14px;flex-wrap:wrap;margin:20px 0}label{display:flex;flex-direction:column;gap:5px;font-size:12px;font-weight:650;color:var(--muted)}select,input,button{font:inherit;min-height:42px;border:1px solid #bbcccc;border-radius:7px;padding:8px 11px;background:#fff;color:var(--ink)}input{width:150px}button{cursor:pointer;font-size:14px;font-weight:650;background:var(--accent);color:#fff;border-color:var(--accent)}button.secondary{background:#fff;color:var(--accent)}button:hover{filter:brightness(.94)}:focus-visible{outline:3px solid #d0a845;outline-offset:3px}.stats{display:grid;grid-template-columns:repeat(3,1fr);gap:14px;margin:18px 0}.stat{padding:18px;background:#f0f7f5;border:1px solid #dcebe6;border-radius:10px}.stat span{display:block;font-size:12px;color:var(--muted)}.stat strong{display:block;font:650 26px/1.3 ui-monospace,monospace;letter-spacing:-.03em;margin:5px 0;overflow-wrap:anywhere}.stat em{font-size:11px;color:var(--muted);font-style:normal}.grid{display:grid;grid-template-columns:1fr 1fr;gap:20px}.record{display:grid;grid-template-columns:repeat(3,1fr);gap:12px}.record>div{background:#f6f8f8;border:1px solid var(--line);border-radius:9px;padding:16px}.record b{display:block;font-size:12px;color:var(--accent);margin-bottom:8px}.record code{font-size:14px;white-space:normal}.tablewrap{overflow:auto}table{width:100%;border-collapse:collapse;font-size:13px}th,td{border-bottom:1px solid #e5eceb;padding:9px 11px;text-align:left;vertical-align:top}th{font-size:11px;text-transform:uppercase;letter-spacing:.055em;color:var(--muted);background:#f6f9f8}td.num{text-align:right;font-family:ui-monospace,monospace;font-variant-numeric:tabular-nums}details{margin:12px 0}summary{cursor:pointer;font-size:13px;font-weight:650;padding:7px 0;color:var(--accent)}pre{max-height:420px;overflow:auto;background:#f3f6f6;padding:14px;border-radius:7px;font:11px/1.5 ui-monospace,monospace;white-space:pre-wrap;word-break:break-word}code{font-family:ui-monospace,monospace}.status{padding:10px 13px;background:var(--pale);border-radius:7px;font-size:13px;font-weight:600;min-height:40px}.status.bad{background:#fff0df;color:var(--warn)}.hash{word-break:break-all;font:11px/1.6 ui-monospace,monospace}.formula{font:14px/1.7 ui-monospace,monospace;background:#f0f5f5;border-radius:7px;padding:14px}.pill{font-size:11px;background:#edf1f0;border-radius:12px;padding:3px 9px;display:inline-block}footer{font-size:12px;color:var(--muted);padding:8px 0}.chartrow{display:grid;grid-template-columns:110px 1fr 90px;gap:10px;align-items:center;margin:10px 0;font-size:12px}.track{height:12px;background:#e5eeeb;border-radius:10px;overflow:hidden}.bar{height:100%;background:var(--accent);border-radius:10px;min-width:2px}.legend{font-size:11px;color:var(--muted)}@media(max-width:740px){.grid,.record,.stats{grid-template-columns:1fr}.stats{gap:8px}.stat{padding:12px}.stat strong{font-size:23px}.controls{gap:9px}.controls label{flex:1;min-width:130px}header{padding:27px 20px}main{padding:20px 14px}.card{padding:17px}.tag{margin:7px 0 0;display:table}.chartrow{grid-template-columns:85px 1fr 72px}}
'''

COMMON_JS='''
const DATA=JSON.parse(document.getElementById('records').textContent);
const $=id=>document.getElementById(id), esc=x=>String(x).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=x=>typeof x==='bigint'?x.toLocaleString('en-US'):Number(x).toLocaleString('en-US');
const interval=x=>x?'['+x.map(v=>Number(v).toPrecision(7)).join(', ')+']':'—';
const big=x=>BigInt(x), flat=x=>Array.isArray(x)?x.flat(Infinity):[x];
function table(headers,rows){return '<div class="tablewrap"><table><thead><tr>'+headers.map(h=>'<th>'+esc(h)+'</th>').join('')+'</tr></thead><tbody>'+rows.map(r=>'<tr>'+r.map((v,i)=>'<td'+(i?' class="num"':'')+'>'+esc(v)+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>'}
function download(data,name){const u=URL.createObjectURL(new Blob([JSON.stringify(data,null,2)],{type:'application/json'}));const a=document.createElement('a');a.href=u;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(u),1000)}
function provenance(){ $('provenance').innerHTML='<p>Physics source commit <code>'+esc(DATA.meta.sourceCommit)+'</code></p>'+table(['Original packet input','SHA-256'],DATA.meta.inputs.map(x=>[x.path,x.sha256]))+'<p class="small">Large integers are serialized losslessly as decimal strings in the embedded view. Hashes above identify the original packet files, not this transformed view. The packet manifest binds this HTML.</p>';}
provenance();
'''


def page(title,description,body,script,data):
    payload=json.dumps(lossless(data),separators=(',',':'),ensure_ascii=False).replace('<','\\u003c')
    return f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; connect-src 'none'; base-uri 'none'; form-action 'none'"><title>{title} · OpenWave observer preview</title><style>{CSS}</style></head><body><header><div class="eyebrow">OpenWave / Mamenas–Visser <span class="tag">LOCAL PREVIEW · NOT HOSTED</span></div><h1>{title}</h1><p>{description}</p></header><main><div class="mantra">IT'S NEVER ABOUT THE STATE. IT'S ALWAYS ABOUT WHAT OBSERVERS MEASURE, COMPARE AND RECORD AS SHARED AGREED-ON CONSENSUS FACTS.</div>{body}<section class="card"><h2>Source and record custody</h2><div id="provenance"></div></section><footer>Self-contained offline HTML. No network requests or external dependencies. It can be hosted unchanged; no public URL or anonymous access has been verified. Calculated finite laws and seeded simulated records are not a physical laboratory acquisition.</footer></main><script id="records" type="application/json">{payload}</script><script>{COMMON_JS}{script}</script></body></html>'''


def row8():
    packet=BASE/'row_08_submission';record,recordhash=read(packet,'evidence/row_08/acceptance_controls/results.json')
    lawpath='dependencies/model/candidate_laws/mamenas_visser/candidate.py'
    lawhash={'path':lawpath,'sha256':sha256((packet/lawpath).read_bytes()).hexdigest()}
    models={}
    for name,m in record['models'].items():
        rows=[]
        for f in m['collection_fates']:
            source=m['source_rows'][f['source_row']]
            # Exact rational source enrollment and signed-outcome weights;
            # displayed table rounds these numbers to twelve decimal places.
            sourcep=round(source['probability']*144)/144
            j=f['wire_terminal'];w=1-2**-20
            p=sourcep/36*(1 if j is None else w**12 if f['complete'] else w**j*(1-w))
            assert abs(p-f['probability'])<5.1e-13
            rows.append([f['reference'],source['input'],source['sign'],source['output'],j,f['complete'],f['source_pair_excess'],f['receiver_excess'],p])
        assert abs(sum(r[-1] for r in rows)-1)<1e-12
        labs=[]
        for lab in m['labs']:
            counts=lab['collection']['draws'];assert len(counts)==len(rows)
            summary={}
            for key,val in lab['collection'].items():
                if key!='draws':summary[key]=val
            labs.append({'seed':lab['seed'],'counts':counts,'summary':summary,'phase':lab['source_phase_banks']})
        models[name]={'theta':m['theta'],'gaps':m['actual_host_relative_generator_gaps'],'rows':rows,'labs':labs,'primary':m['positive_energy_primary']}
    data={'meta':{'sourceCommit':COMMIT,'inputs':[recordhash,lawhash]},'models':models,'wire':record['wire_geometry'][:2]}
    body='''<section class="card"><h2>OW-08 · Original-start record sampler</h2><p class="small">Fresh browser draws from the verified complete finite instrument law. This samples observable outcome categories; it does not evolve a hidden carrier, fabricate archived tapes, or perform a prospective registered run.</p><div class="notice">The native and global θ=0 controls retain identical comparisons, source enrollment and collection geometry. θ=0 still transports material and cancels charge, but its recalculated source generator releases zero energy.</div><div class="controls"><label>Law<select id="model"><option value="native">Native θ=π/5</option><option value="zero_generator">Changed law θ=0</option></select></label><label>Browser seed<input id="seed" type="number" value="20261129" min="0" max="4294967295"></label><label>Batch size<select id="batch"><option>100</option><option selected>10000</option><option>100000</option></select></label><button id="one">Draw one start</button><button id="draw">Draw batch</button><button class="secondary" id="reset">Reset</button></div><div class="stats"><div class="stat"><span>Original starts drawn</span><strong id="total">0</strong><em>Every outcome remains counted</em></div><div class="stat"><span>Charged-pair material collected</span><strong id="material">0</strong><em>Source defects removed, neutral recipient</em></div><div class="stat"><span>Positive generator-energy events</span><strong id="positive">0</strong><em>Zero in the θ=0 control</em></div></div><div id="sampling-status" class="status" aria-live="polite">Choose a law and draw original starts.</div><div id="fates"></div><h3>Last drawn observer record</h3><div id="record" class="record"></div><details><summary>Last qualifying record, with the original denominator retained</summary><div id="qualifying" class="record"></div></details><p class="small">The sampler reconstructs the exact rational source weights and 20-attempt retry marginal from the source-bound probability table. All 4,920 terminal categories remain eligible. It does not divide by a stopped clock or carry native energy labels into θ=0.</p></section><section class="card"><h2>Archived verification</h2><div class="controls"><label>Archived station<select id="lab"><option value="0">927101</option><option value="1">927113</option></select></label><button class="secondary" id="archive">Recount archived starts</button><button class="secondary" id="export">Download selected law records</button></div><div id="archive-result"></div><details><summary>Raw archived source-clock quadratures</summary><pre id="phase-raw"></pre></details></section>'''
    script=Path(__file__).with_name('row8.js').read_text()
    (packet/'simulator.html').write_text(page('Charge cancellation. Neutral energy received.','Follow only the records: source enrollment, comparison sign, returned levels and exterior meter. All refusals are part of the experiment.',body,script,data))


def row9():
    packet=BASE/'row_09_submission';weak,wh=read(packet,'evidence/weak_inertia/results.json');current,ch=read(packet,'evidence/current_attachment/results.json')
    lawpath='dependencies/model/candidate_laws/mamenas_visser/candidate.py'
    inputs=[wh,ch]
    if (packet/lawpath).is_file():inputs.append({'path':lawpath,'sha256':sha256((packet/lawpath).read_bytes()).hexdigest()})
    # All scientific source/current records are retained; no huge count is cast
    # through an IEEE double before its lossless decimal serialization.
    data={'meta':{'sourceCommit':COMMIT,'inputs':inputs},'weak':weak,'current':current}
    body='''<section class="card"><h2>OW-09 · Recount the observer archive</h2><p class="small">Archived calculated instruments and seeded simulated counts. A combined rail-correlation bank contains 2⁶³ original starts. The browser reads and recounts those records; it does not pretend to execute those trials live.</p><div class="controls"><label>Inertia station<select id="lab"><option>959061</option><option>959073</option></select></label><label>Native guide<select id="level"><option value="0">8 owners</option><option value="1">16 owners</option><option value="2" selected>32 owners</option></select></label><label>Signed winding<select id="winding"><option>1</option><option>-1</option><option>2</option><option>-2</option></select></label><label>Record cohort<select id="cohort"><option value="weak">Weak native source</option><option value="reference">Fixed √2 reference</option><option value="heavy">Same source, eight native turns</option></select></label><label>Terminal stop<select id="stop"><option value="first">First lag</option><option value="second" selected>Double lag</option></select></label><button id="recount">Recount selected bank</button></div><div class="stats"><div class="stat"><span>Inertia / fixed reference · 99% interval</span><strong id="ratio">—</strong><em>Same rod; measured hand-duration ratio</em></div><div class="stat"><span>Accepted direction records</span><strong id="accepted">—</strong><em id="original">All original starts retained</em></div><div class="stat"><span>Source minus host current · 99%</span><strong id="charge">—</strong><em>Linked all-input current calibration</em></div></div><div class="formula">Measured q + Cₙ + C₂ₙ → v² → tan γ<br>m(curvature) = ℏ T tan γ / ℓ²; the same rod cancels in the comparison.</div><div id="status" class="status" aria-live="polite">Select an archived record.</div></section><div class="grid"><section class="card"><h2>Raw direction counts</h2><p class="small">Fixed, unresolved e+R or e+L launch polarizers preserve q. The internal f ray changes; the same emitted material continues. The columns read its actual terminal flight rail.</p><div id="counts"></div><div id="readout"></div></section><section class="card"><h2>Every original-start disposition</h2><p class="small">Exact integer totals, including source failures, coherent preparation refusals, launch polarizers and native wire timeouts.</p><div id="stops"></div></section></div><section class="card"><h2>Controls and the same-source join</h2><div id="controls"></div><p class="small">The current identity covers every internal polarization in the admitted sector block. The weak source's tag receipts discharge that premise. The linked current calibration is a separate source/host cohort, not a claim that fresh weak-specific current shots were acquired here. The cooled donor remains in the field; no stock is silently reset.</p><div id="source"></div><details><summary>Raw current calibration on edge (4,5)</summary><pre id="current-raw"></pre></details><details><summary>Complete selected direction record</summary><pre id="raw"></pre></details><details><summary>Original source sign and level calibration</summary><div id="source-counts"></div></details><div class="controls"><button class="secondary" id="export">Download selected observer records</button></div></section>'''
    script=Path(__file__).with_name('row9.js').read_text()
    (packet/'simulator.html').write_text(page('A neutral source. A measured light inertia.','Explore the actual source, current comparison, native transport and strong reference on the same apparatus. The finest weak cohort is at least 19 times lighter in this finite operational measurement.',body,script,data))


if __name__=='__main__':row8();row9()

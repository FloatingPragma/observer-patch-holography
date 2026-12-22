"""Check the maintainer-only proposal against the exact pinned upstream sources."""
from pathlib import Path
from collections import Counter
from hashlib import sha256,sha1
import ast,json,re,subprocess,sys,tarfile,tempfile

HERE=Path(__file__).resolve().parent
DELIVERY=HERE.parent
ORDER=['M5','M7','M4','M6','M10','M8','M9']
ICON=re.compile(r'(✅|⚠️|❌|🚧)')
HEAD=re.compile(r'^#{2,4} .*\((M\d+)\)\s*$',re.M)


def cells(line):return [s.strip() for s in re.split(r'(?<!\\)\|',line)[1:-1]]


def parse(text):
    model=None;tables=[];table=[]
    for line in text.splitlines()+['']:
        m=HEAD.fullmatch(line)
        if m:model=m.group(1)
        if line.startswith('|'):table.append(cells(line))
        elif table:tables.append((model,table));table=[]
    summary={};matrix={};board={};orders={}
    for model,rows in tables:
        h=rows[0]
        if 'SCORE-BOARD' in h[0] or h[0]=='Criteria' and len(h)>2:
            kind='scoreboard' if 'SCORE-BOARD' in h[0] else 'matrix'
            pattern=r'\((M\d+)\)' if kind=='scoreboard' else r'^\[(M\d+)\]'
            indices={re.search(pattern,c).group(1):i for i,c in enumerate(h) if re.search(pattern,c)}
            orders[kind]=list(indices)
            for row in rows[2:]:
                assert len(row)==len(h)
                if not row[0] or row[0].startswith('**') and kind=='matrix':continue
                for key,i in indices.items():(board if kind=='scoreboard' else matrix)[row[0],key]=row[i]
        elif len(h)==2 and h[0]=='Criteria' and model in ORDER:
            for row in rows[2:]:
                assert len(row)==2
                if row[1].strip():summary[row[0],model]=row[1]
    matches=list(HEAD.finditer(text));sections={}
    for i,m in enumerate(matches):
        if i+1<len(matches):end=matches[i+1].start()
        else:
            tail=re.search(r'^#{1,2} ',text[m.end():],re.M);assert tail;end=m.end()+tail.start()
        sections[m.group(1)]=text[m.start():end]
    orders['sections']=[m.group(1) for m in matches]
    return {'summary':summary,'matrix':matrix,'board':board,'orders':orders,'sections':sections}


def main():
    source=json.loads((HERE/'UPSTREAM_SOURCE.json').read_text())
    archive=HERE/'upstream_live_docs_88bc.tar.gz';linter=HERE/'check_models_md_88bc.py'
    assert sha256(archive.read_bytes()).hexdigest()==source['live_doc_snapshot_sha256']
    assert sha256(linter.read_bytes()).hexdigest()==source['linter_sha256']
    proposal=(DELIVERY/'MODELS_MAINTAINER_PROPOSAL.md').read_text()
    patch=DELIVERY/'MODELS_MAINTAINER_PROPOSAL.patch'
    with tempfile.TemporaryDirectory(prefix='ow-models-validation-') as tmp:
        root=Path(tmp)
        with tarfile.open(archive) as tf:
            for member in tf.getmembers():
                assert member.isfile() and member.name in source['live_docs']
                dest=root/member.name;assert dest.resolve().is_relative_to(root.resolve())
                value=tf.extractfile(member).read();assert sha256(value).hexdigest()==source['live_docs'][member.name]
                dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(value)
        base=(root/'MODELS.md').read_bytes()
        assert sha256(base).hexdigest()==source['MODELS_sha256']
        assert sha1(b'blob '+str(len(base)).encode()+b'\0'+base).hexdigest()==source['MODELS_git_blob']
        checked=subprocess.run(['git','apply','--check',str(patch.resolve())],cwd=root,capture_output=True,text=True)
        assert checked.returncode==0,checked.stderr
        applied=subprocess.run(['git','apply',str(patch.resolve())],cwd=root,capture_output=True,text=True)
        assert applied.returncode==0,applied.stderr
        assert (root/'MODELS.md').read_text()==proposal
        path=root/'dev_docs/utils/check_models_md.py';path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(linter.read_bytes())
        lint=subprocess.run([sys.executable,'-B',str(path)],capture_output=True,text=True)
        assert lint.returncode==0,lint.stdout+lint.stderr
    old=parse(base.decode());new=parse(proposal)
    assert new['orders']=={k:ORDER for k in ('scoreboard','matrix','sections')},new['orders']
    assert len(new['summary'])==len(new['matrix'])==217
    unchanged=0
    for kind in ('summary','matrix','board'):
        assert set(old[kind])==set(new[kind]),kind
        for key,value in old[kind].items():
            if key[1]!='M10':assert new[kind][key]==value,(kind,key);unchanged+=1
    for m in ORDER:
        if m!='M10':assert old['sections'][m]==new['sections'][m],m
    criteria={c for c,m in new['summary'] if m=='M10'};assert len(criteria)==31
    counts=Counter(ICON.search(new['summary'][c,'M10']).group(1) for c in criteria)
    assert counts=={'✅':2,'🚧':29},counts
    for key,cell in new['summary'].items():assert new['matrix'][key]==ICON.search(cell).group(1),key
    scores={m:Counter(ICON.search(cell).group(1) for (c,k),cell in new['summary'].items() if k==m) for m in ORDER}
    ranking=sorted(ORDER,key=lambda m:(-(scores[m]['✅']+scores[m]['⚠️']),-scores[m]['✅'],scores[m]['❌']))
    assert ranking==ORDER
    # Extract the word-count function byte-for-byte from the pinned official tool.
    module=ast.parse(linter.read_text());needed=[n for n in module.body if isinstance(n,(ast.Import,ast.ImportFrom)) or isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id in ('LINK','TAG') for t in n.targets) or isinstance(n,ast.FunctionDef) and n.name=='prose_words'];scope={};exec(compile(ast.Module(body=needed,type_ignores=[]),'<pinned-official-helper>','exec'),scope)
    words={};packet_match={}
    for row,name in [('08','Antimatter + annihilation'),('09','Neutrinos (neutral states)')]:
        cell=new['summary'][name,'M10'];words[name]=len(scope['prose_words'](cell));assert words[name]<=65
        packet=DELIVERY.parent/f'row_{row}_submission/CELL.md';body=packet.read_text().strip()
        if row=='09':body=body.split('\n\n')[1]
        else:body=body.removeprefix('✅').strip()
        packet_match[row]=body==cell.split('<br>')[1].strip();assert packet_match[row]
    result={'verdict':'PASS for formatting and exact conditional column proposal; no evidence award or maintainer action claimed','upstream_commit':source['commit'],'upstream_MODELS_git_blob':source['MODELS_git_blob'],'upstream_MODELS_sha256':source['MODELS_sha256'],'official_linter_sha256':source['linter_sha256'],'official_linter_exit':lint.returncode,'official_linter_stdout':lint.stdout,'live_docs_checked':len(source['live_docs']),'proposal_sha256':sha256(proposal.encode()).hexdigest(),'patch_sha256':sha256(patch.read_bytes()).hexdigest(),'patch_application_exact':True,'proposed_model_order':ORDER,'m10_cells':31,'m10_counts':dict(counts),'official_prose_word_counts':words,'cell_prose_matches_packet_CELL':packet_match,'other_model_entries_unchanged':unchanged,'other_model_section_bytes_unchanged':True,'scope':'Maintainer-only replacement conditional on a new source/pin decision. Author-side changes remain restricted to the nominated column cells. Public source/release, canonical briefing integration and evidence acceptance are outside this format check.'}
    (DELIVERY/'MODELS_FORMAT_CHECK.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    layout=DELIVERY/'PIN_LAYOUT_PROPOSAL.json';meta=json.loads(layout.read_text());meta.update(proposed_MODELS_sha256=result['proposal_sha256'],proposal_patch_sha256=result['patch_sha256'],patch_application_verified=True,proposed_model_order=ORDER,format_validation_report='MODELS_FORMAT_CHECK.json');layout.write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(result,ensure_ascii=False,indent=2))


if __name__=='__main__':main()

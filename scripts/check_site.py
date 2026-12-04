import json, pathlib, re, sys
root=pathlib.Path('.')
data=json.loads((root/'research-status.json').read_text())
assert isinstance(data['updated'],str)
for key, fields in [('studies',('id','title','status')),('milestones',('date','description'))]:
    assert isinstance(data[key],list)
    for row in data[key]:
        assert all(isinstance(row.get(f),str) and row[f] for f in fields)
assert len({s['id'] for s in data['studies']})==len(data['studies'])
missing=[]
for p in root.rglob('*.md'):
    if any(part.startswith('.') or part=='_site' for part in p.parts): continue
    companion=p.with_suffix('.html')
    if p==root/'index.md': companion=root/'index-source.html'
    if not companion.exists(): missing.append(str(p))
if missing: print('Missing HTML companions:', *missing, sep='\n'); sys.exit(1)
for p in pathlib.Path('_site').rglob('*'):
    assert not re.search(r'alspac-(access-inquiry|correspondence)',p.name), 'Restricted file in build'
print('Registry, companion and restricted filename checks passed')

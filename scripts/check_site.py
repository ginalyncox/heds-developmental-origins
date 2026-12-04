import json, pathlib, re, sys
root=pathlib.Path('.')
data=json.loads((root/'_data/research_status.json').read_text())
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

assert json.loads((root/'_site/research-status.json').read_text()) == data
from html.parser import HTMLParser
from urllib.parse import urlsplit, unquote
class Links(HTMLParser):
    def __init__(self): super().__init__(); self.links=[]
    def handle_starttag(self,tag,attrs):
        a=dict(attrs)
        if tag in ('a','link','script','img'):
            v=a.get('href') or a.get('src')
            if v: self.links.append(v)
site=root/'_site'
missing_links=[]
for p in site.rglob('*.html'):
    parser=Links(); parser.feed(p.read_text(encoding='utf-8'))
    for link in parser.links:
        u=urlsplit(link)
        if u.scheme or u.netloc or not u.path: continue
        path=unquote(u.path)
        if path.startswith('/heds-developmental-origins/'):
            dest=site/path.removeprefix('/heds-developmental-origins/')
        elif path.startswith('/'): continue
        else: dest=p.parent/path
        if not dest.exists(): missing_links.append((str(p),link))
for p,link in missing_links: print('Broken internal link:',p,link)
print('Internal link audit:',len(missing_links),'missing targets (advisory)')

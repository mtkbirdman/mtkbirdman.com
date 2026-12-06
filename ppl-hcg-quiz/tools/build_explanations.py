"""Convert a reviewed HTML set into runtime JSON. No rewriting of the text.
The original HTML remains the source of truth. Image names are recorded by hash.
Use data-filename on future img tags or add the hash/name to the manifest.
"""
import argparse
import base64
import csv
import hashlib
import json
import re
from pathlib import Path
from urllib.parse import urlsplit

from bs4 import BeautifulSoup, Tag
from PIL import Image
from io import BytesIO

ROOT = Path(__file__).resolve().parents[1]
COLORS = {'#f2cf32':'yellow', '#2166c3':'blue', '#31844c':'green', '#ffffff':'white', '#cc3535':'red'}
TAGS = set('p div span strong em b i ul ol li sub sup br table thead tbody tr th td h4 h5 a'.split())
CLASSES = set('eq frac aligned choice-checks choice-note solution conclusion note cg-derivation footnote-ref swatch swatch-yellow swatch-blue swatch-green swatch-white swatch-red overline'.split())


def read_questions(root=ROOT):
    with (root/'question.csv').open(encoding='utf-8-sig', newline='') as f:
        rows = list(csv.reader(f))
    assert rows[0] == ['Label','Year','Month','Subject ','No','QuestionState','Answer','Figure','Option1','Option2','Option3','Option4']
    result = {f'{int(r[1]):04}-{int(r[2]):02}-{r[3][-4:-1]}-{r[4][-2:]}':r for r in rows[1:]}
    assert len(result)==len(rows)-1
    return result


def convert(period, subject, root=ROOT, write=False):
    """Return the exact generated data and figure bytes; write only after validation."""
    if not re.fullmatch(r'\d{4}-(0[1-9]|1[0-2])',period) or subject not in ('P22','P26','P49','P28'):
        raise ValueError('Invalid period or subject')
    source = root/'authoring'/'approved'/period/f'{subject}.html'
    soup = BeautifulSoup(source.read_text(encoding='utf-8'), 'html.parser')
    manifest = json.loads((root/'authoring/figure-manifest.json').read_text(encoding='utf-8'))
    questions = read_questions(root)
    out, images = {}, {}
    for sec in soup.select('body > section'):
        number = re.fullmatch(r'q(\d{2})', sec['id']).group(1)
        qid = f'{period}-{subject}-{number}'
        row = questions[qid]
        assert qid not in out, qid
        assert sec.select_one('.question').get_text() == row[5], qid
        assert [p.get_text() for p in sec.select('.option')] == row[8:12], qid
        assert sec.select_one('.answer').get_text() == f'公表正答：選択肢（{row[6]}）', qid
        blocks, references, related = [], [], []
        active = False
        for node in sec.find_all(recursive=False):
            if node.name == 'h3' and node.get_text() == '解説':
                active = True
                continue
            if not active or 'review' in node.get('class',[]):
                continue
            if node.name == 'h3' and node.get_text() in ('関連記事','参考文献'):
                continue
            if 'refs' in node.get('class',[]) or 'related' in node.get('class',[]):
                target = references if 'refs' in node.get('class',[]) else related
                for anchor in node.find_all('a'):
                    url = anchor['href']
                    assert urlsplit(url).scheme in ('http','https') and urlsplit(url).netloc
                    target.append({'title':anchor.get_text(), 'url':url})
                continue
            # Split any container with a nested figure, retaining its class on each side.
            # This preserves the original ordering (notably Q07). No figure is embedded in HTML.
            parts = [node]
            if node.name != 'figure' and node.find('figure'):
                assert all(f.parent is node for f in node.find_all('figure')), qid
                parts = []
                wrapper = BeautifulSoup('', 'html.parser').new_tag(node.name, attrs=dict(node.attrs))
                for child in list(node.contents):
                    if isinstance(child,Tag) and child.name == 'figure':
                        if wrapper.get_text(strip=True): parts.append(wrapper)
                        parts.append(child.extract())
                        wrapper = BeautifulSoup('', 'html.parser').new_tag(node.name, attrs=dict(node.attrs))
                    else:
                        wrapper.append(child.extract())
                if wrapper.get_text(strip=True): parts.append(wrapper)
            for part in parts:
                if part.name == 'figure':
                    img = part.img
                    prefix, payload = img['src'].split(',',1)
                    assert prefix == 'data:image/png;base64', qid
                    data = base64.b64decode(payload, validate=True)
                    with Image.open(BytesIO(data)) as decoded:
                        assert decoded.format == 'PNG'
                        decoded.verify()
                    digest = hashlib.sha256(data).hexdigest()
                    name = manifest.get(digest, img.get('data-filename'))
                    if not name or not re.fullmatch(r'[a-zA-Z0-9_-]+\.png', name):
                        raise ValueError(f'Figure requires a stable filename: {qid}, {digest}')
                    assert name not in images or images[name] == data
                    images[name] = data
                    blocks.append({'figure':name,'alt':img['alt'],'caption':part.figcaption.get_text()})
                    continue
                if part.name == 'h3': part.name = 'h4'
                for heading in part.find_all('h4'):
                    heading.name = 'h5'
                for tag in [part,*part.find_all(True)]:
                    assert tag.name in TAGS, (qid,tag.name)
                    if 'style' in tag.attrs:
                        style = tag.attrs.pop('style')
                        if style == 'border-top:1px solid': tag['class'] = ['overline']
                        elif style.startswith('background:') and style[11:] in COLORS:
                            tag['class'] = ['swatch','swatch-'+COLORS[style[11:]]]
                        else: raise ValueError(f'Unsupported style {style}')
                    assert set(tag.attrs) <= {'class','id','href','aria-label'}, (qid,tag.attrs)
                    assert set(tag.get('class',[])) <= CLASSES, (qid,tag.attrs)
                    if tag.has_attr('href'):
                        assert re.fullmatch(r'#q\d{2}-note\d+',tag['href']), (qid,tag['href'])
                    if tag.has_attr('id'):
                        assert re.fullmatch(r'q\d{2}-note\d+',tag['id']), (qid,tag['id'])
                blocks.append({'html':str(part)})
        assert blocks and references, qid
        out[qid] = {'blocks':blocks,'references':references,'related_articles':related}
    assert len(out)==20 and set(out)=={k for k in questions if k.startswith(f'{period}-{subject}-')}
    if write:
        # Do not overwrite a shared image with different bytes inadvertently.
        for name, data in images.items():
            path = root/'explanation-fig'/name
            if path.exists() and path.read_bytes()!=data:
                raise ValueError(f'Existing shared figure differs: {name}; use a new filename')
        for name,data in images.items(): (root/'explanation-fig'/name).write_bytes(data)
        dest=root/'explanations'/period/f'{subject}.json'
        dest.parent.mkdir(parents=True,exist_ok=True)
        dest.write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    return out,images


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--period',required=True)
    parser.add_argument('--subject',required=True)
    args=parser.parse_args()
    out,images=convert(args.period,args.subject,write=True)
    print(f'{len(out)} explanations, {len(images)} figures')

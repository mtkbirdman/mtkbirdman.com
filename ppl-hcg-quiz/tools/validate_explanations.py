"""Validate all sets, and compare every published approved set to its HTML source."""
import json
import re
from pathlib import Path
from urllib.parse import urlsplit
from bs4 import BeautifulSoup
from PIL import Image
from build_explanations import ROOT, TAGS, CLASSES, convert, read_questions


def validate(root=ROOT):
    questions=read_questions(root)
    total=0; figures=set(); refs=related=notes=equations=0
    for path in sorted((root/'explanations').glob('*/*.json')):
        period,subject=path.parent.name,path.stem
        data=json.loads(path.read_text(encoding='utf-8'))
        assert isinstance(data,dict),path
        source=root/'authoring'/'approved'/period/f'{subject}.html'
        if source.exists():
            expected,images=convert(period,subject,root)
            assert data==expected, f'Approved HTML differs: {path}'
            for name,b in images.items(): assert (root/'explanation-fig'/name).read_bytes()==b,name
        for qid,e in data.items():
            assert qid in questions and qid.startswith(f'{period}-{subject}-'),qid
            assert set(e)=={'blocks','references','related_articles'} and e['blocks'],qid
            markup=[]
            for block in e['blocks']:
                if 'html' in block:
                    assert set(block)=={'html'} and isinstance(block['html'],str)
                    markup.append(block['html'])
                else:
                    assert set(block)=={'figure','alt','caption'} and all(isinstance(x,str) for x in block.values())
                    name=block['figure'];assert re.fullmatch(r'[\w-]+\.(png|svg|jpg|jpeg|webp)',name,re.ASCII),name
                    image_path=root/'explanation-fig'/name
                    assert image_path.is_file(),name
                    if image_path.suffix!='.svg':
                        with Image.open(image_path) as im: im.verify()
                    figures.add(name)
            soup=BeautifulSoup(''.join(markup),'html.parser')
            ids=[x['id'] for x in soup.select('[id]')]
            anchors=[x['href'][1:] for x in soup.select('a[href^="#"]')]
            assert len(ids)==len(set(ids)) and sorted(ids)==sorted(anchors),qid
            assert not soup.select('.review') and '編集・確認事項（非公開）' not in soup.get_text(),qid
            for tag in soup.find_all(True):
                assert tag.name in TAGS and set(tag.attrs)<={'class','id','href','aria-label'},qid
                assert set(tag.get('class',[]))<=CLASSES,qid
                if tag.has_attr('href'): assert tag['href'].startswith('#') and tag['href'][1:] in ids,qid
            for field in ('references','related_articles'):
                for link in e[field]:
                    assert set(link)=={'title','url'} and link['title']
                    u=urlsplit(link['url']);assert u.scheme in ('http','https') and u.netloc
            total+=1;refs+=len(e['references']);related+=len(e['related_articles']);notes+=len(ids);equations+=len(soup.select('.eq'))
    print(f'{len(questions)} questions; {total} explanations; {len(figures)} figures; {equations} equations; {notes} footnotes; {refs} references; {related} related articles')
    return total,figures,notes,equations,refs,related

if __name__=='__main__':validate()

import json
import hashlib
import subprocess
import sys
from collections import Counter
from pathlib import Path
from bs4 import BeautifulSoup
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools'))
from build_explanations import read_questions
from validate_explanations import validate


def test_approved_data():
    assert len(read_questions())==560
    count,figs,notes,eq,refs,related=validate()
    assert (count,len(figs),notes,eq,refs,related)==(60,29,23,80,107,10)
    manifest=json.loads((ROOT/'authoring/figure-manifest.json').read_text())
    assert manifest=={hashlib.sha256(f.read_bytes()).hexdigest():f.name for f in (ROOT/'explanation-fig').glob('*.png')}
    for period in ('2026-06','2024-08','2023-07'):
        data=json.loads((ROOT/f'explanations/{period}/P26.json').read_text())
        src=BeautifulSoup((ROOT/f'authoring/approved/{period}/P26.html').read_text(),'html.parser')
        for sec in src.select('body > section'):
            qid=f'{period}-P26-'+sec['id'][1:]; e=data[qid]
            for node in list(sec.find_all(recursive=False)):
                if node.name=='h3' and node.get_text()=='解説':break
                node.decompose()
            for tag in sec.select('.review,.kicker,.question,.option,.answer,.refs,.related,h2'):tag.decompose()
            for tag in sec.find_all('h3'):
                if tag.get_text() in ('解説','関連記事','参考文献'):tag.decompose()
            normalize=lambda t: ''.join(t.split())
            expected=normalize(sec.get_text())
            actual=normalize(''.join(BeautifulSoup(b['html'],'html.parser').get_text() if 'html' in b else b['caption'] for b in e['blocks']))
            assert actual==expected,qid
        assert len(data)==20


def test_php_render():
    out=subprocess.check_output(['php',str(ROOT/'tests/render.php')],text=True,encoding='utf-8')
    s=BeautifulSoup(out,'html.parser');questions=json.loads(s.select_one('.ppl-hcg-quiz-data').string)
    assert len(questions)==560 and len({q['id'] for q in questions})==560
    assert Counter(q['subject'] for q in questions)==dict.fromkeys(['航空工学(P26)','航空気象(P22)','空中航法(P49)','航空法規(P28)'],140)
    assert sum(q['figureMissing'] for q in questions)==5
    assert sum(q['explanation'] is not None for q in questions)==60
    assert len({q['label'] for q in questions})==28
    assert {q['id'] for q in questions if q['optionCount']==3}=={'2023-07-P26-02','2023-07-P26-07'}
    assert all(q['optionCount'] in (3,4) and 1<=q['answer']<=q['optionCount'] and len(q['options'])==4 for q in questions)
    approved={}
    for period in ('2026-06','2024-08','2023-07'):
        approved.update(json.loads((ROOT/f'explanations/{period}/P26.json').read_text()))
    for q in questions:
        if q['id'] in approved:assert q['explanation']==approved[q['id']]

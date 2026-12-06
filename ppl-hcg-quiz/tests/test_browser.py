"""Chromium UI test: actual plugin JS/CSS, CLI PHP output with WP API stubs."""
import base64, json, os, shutil, subprocess
from pathlib import Path
import mimetypes
from playwright.sync_api import sync_playwright
from bs4 import BeautifulSoup
ROOT=Path(__file__).resolve().parents[1]


def test_browser():
    body=subprocess.check_output(['php',str(ROOT/'tests/render.php')],text=True,encoding='utf-8')
    data=json.loads(BeautifulSoup(body,'html.parser').select_one('.ppl-hcg-quiz-data').string)
    # Network-free browser fixture: embed the same CSS/JS, substitute data URLs
    # only at the two image URL assignments. Test real HTTP on deployed WordPress.
    assets={}
    for folder in ('fig','explanation-fig'):
        for f in (ROOT/folder).iterdir():
            if f.suffix.lower() in ('.png','.jpg','.jpeg','.webp','.svg'):
                assets[folder+'/'+f.name]='data:'+mimetypes.guess_type(f.name)[0]+';base64,'+base64.b64encode(f.read_bytes()).decode()
    js=(ROOT/'question.js').read_text(encoding='utf-8')
    for old,new in [('root.dataset.figureUrl + encodeURIComponent(question.figure)',"testAssets['fig/'+question.figure]"),('root.dataset.explanationFigureUrl + encodeURIComponent(block.figure)',"testAssets['explanation-fig/'+block.figure]")]:
        assert js.count(old)==1
        js=js.replace(old,new)
    css=(ROOT/'style.css').read_text(encoding='utf-8')
    html='<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><style>'+css+'</style><body style="max-width:900px;margin:8px auto;padding:8px">'+body+body+'<script>const testAssets='+json.dumps(assets)+';'+js+'</script></body></html>'
    with sync_playwright() as p:
        executable=os.getenv('PPL_CHROMIUM') or shutil.which('chromium') or shutil.which('chromium-browser')
        browser=p.chromium.launch(executable_path=executable,args=['--no-sandbox'])
        page=browser.new_page(viewport={'width':1280,'height':900});errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
        page.set_content(html);roots=page.locator('.ppl-hcg-quiz');root=roots.nth(0)
        assert root.locator('select option').count()==33
        report=page.evaluate('''() => {
            const root=document.querySelector('.ppl-hcg-quiz'), select=root.querySelector('select');
            const data=JSON.parse(root.querySelector('.ppl-hcg-quiz-data').textContent);
            const number=root.querySelector('.ppl-hcg-quiz-number'), label=root.querySelector('.ppl-hcg-quiz-label');
            const next=root.querySelector('.ppl-hcg-quiz-next'), exp=root.querySelector('.ppl-hcg-quiz-explanation');
            const map=new Map(data.map(q=>[q.label+'|'+q.number,q])); let total=0,graded=0,skipped=0,withExp=0;
            const sizes=[];
            for (const opt of Array.from(select.options)) {
              select.value=opt.value;select.dispatchEvent(new Event('change'));
              const subset=data.filter(q=>opt.dataset.mode==='all'||(opt.dataset.mode==='subject'&&q.subject===opt.value)||(opt.dataset.mode==='label'&&q.label===opt.value));
              const n=opt.dataset.mode==='label'?subset.length:new Set(subset.filter(q=>!q.figureMissing).map(q=>JSON.stringify([q.subject,q.statement.trim(),q.options.map(s=>s.trim()),q.answer,q.figure]))).size;
              sizes.push(n);const seen=new Set();let first;
              for(let i=0;i<n;i++){
                const key=label.textContent+'|'+number.textContent, q=map.get(key);
                if(!q||seen.has(key)||!exp.hidden||exp.childElementCount!==0)throw Error('question/reset '+key);
                if(i===0)first=key;seen.add(key);total++;
                if(q.figureMissing){if(next.disabled)throw Error('skip');skipped++;}
                else{
                  if(!next.disabled)throw Error('premature next');
                  for(const b of root.querySelectorAll('.ppl-hcg-quiz-options button')) {
                    const hidden=Number(b.dataset.choice)>q.optionCount;
                    if(b.hidden!==hidden || b.disabled!==hidden) throw Error('choice count '+key);
                  }
                  const choice=i%3===0?q.answer:i%3===1?(q.answer%q.optionCount)+1:0;
                  root.querySelector(`button[data-choice="${choice}"]`).click();graded++;
                  if(next.disabled||root.querySelector('.ppl-hcg-quiz-answer').textContent!==(choice===q.answer?'正解':'不正解'))throw Error('grading '+key);
                  if(exp.hidden===Boolean(q.explanation))throw Error('explanation visibility '+key);
                  if(q.explanation)withExp++;
                }
                next.click();
              }
              if(label.textContent+'|'+number.textContent!==first)throw Error('cycle');
            }
            return {total,graded,skipped,withExp,sizes};
        }''')
        assert report['sizes'][:5]==[403,83,103,113,104],report
        assert (report['total'],report['graded'],report['skipped'])==(1366,1361,5),report
        assert report['withExp']==168,report
        for period in ('2026-06','2024-08','2023-07'):
            label=next(q['label'] for q in data if q['id']==f'{period}-P26-01')
            approved=[q for q in data if q['id'].startswith(f'{period}-P26-')]
            root.locator('select').select_option(label=label)
            exp=root.locator('.ppl-hcg-quiz-explanation')
            for i,q in enumerate(approved,1):
                root.locator(f'button[data-choice="{q["answer"]}"]').click()
                assert exp.is_visible()
                assert root.locator('.ppl-hcg-quiz-options button:visible').count()==q['optionCount']
                if q['figure']!='-' and not q['figureMissing']:
                    root.locator('.ppl-hcg-quiz-figure img').evaluate('(el) => el.decode()')
                assert exp.locator('img').count()==sum('figure' in b for b in q['explanation']['blocks'])
                for img in exp.locator('img').all():img.evaluate('(el) => el.decode()')
                assert exp.locator('.ppl-hcg-quiz-references li').count()==len(q['explanation']['references'])
                for a in exp.locator('.footnote-ref a').all():
                    href=a.get_attribute('href');assert exp.locator('[id="'+href[1:]+'"]').count()==1
                assert '編集・確認事項（非公開）' not in exp.inner_text()
                if period in ('2026-06','2024-08') and i==16: assert exp.locator('.swatch').count()==5
                if q['explanation']['related_articles']:
                    assert exp.locator('h4').all_text_contents()[-2:]==['関連記事','参考文献']
                if os.getenv('PPL_SCREENSHOTS') and i in (2,3,5,7,9,12,13,14,16,20):
                    dest=Path(os.environ['PPL_SCREENSHOTS']);dest.mkdir(parents=True,exist_ok=True);exp.screenshot(path=str(dest/f'{period}-q{i:02}-desktop.png'))
                root.locator('.ppl-hcg-quiz-next').click()
        label=next(q['label'] for q in data if q['id']=='2026-06-P26-01')
        for r in [roots.nth(0),roots.nth(1)]:
            r.locator('select').select_option(label=label);r.locator('button[data-choice="0"]').click();r.locator('.ppl-hcg-quiz-next').click();r.locator('button[data-choice="0"]').click()
        ids=page.locator('.ppl-hcg-quiz-explanation [id]').evaluate_all('(els)=>els.map(x=>x.id)');assert len(ids)==len(set(ids))==2
        href=root.locator('.footnote-ref a').first.get_attribute('href');root.locator('.footnote-ref a').first.click();assert page.evaluate('location.hash')==href
        page.set_viewport_size({'width':390,'height':850})
        for period in ('2026-06','2024-08','2023-07'):
            label=next(q['label'] for q in data if q['id']==f'{period}-P26-01')
            approved=[q for q in data if q['id'].startswith(f'{period}-P26-')]
            root.locator('select').select_option(label=label)
            for i,q in enumerate(approved,1):
                root.locator('button[data-choice="0"]').click()
                assert page.evaluate('document.documentElement.scrollWidth <= innerWidth+1'),i
                if os.getenv('PPL_SCREENSHOTS') and i in (2,5,9,12,13,14,16,20):
                    exp.screenshot(path=str(Path(os.environ['PPL_SCREENSHOTS'])/f'{period}-q{i:02}-mobile.png'))
                root.locator('.ppl-hcg-quiz-next').click()
        assert not errors,errors
        print(report)
        browser.close()

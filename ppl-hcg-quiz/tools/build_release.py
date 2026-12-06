"""Build one installable ZIP, including authoring sources and development tools."""
import argparse
import re
import zipfile
from pathlib import Path
from validate_explanations import validate, ROOT


def build(output=None):
    validate()
    version=re.search(r'^ \* Version: (\S+)',(ROOT/'ppl-hcg-quiz.php').read_text(encoding='utf-8'),re.M).group(1)
    output=Path(output or ROOT.parent/f'ppl-hcg-quiz_v{version}.zip').resolve()
    output.parent.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(output,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for file in sorted(ROOT.rglob('*')):
            rel=file.relative_to(ROOT)
            if not file.is_file() or file.is_symlink() or file==output:continue
            if any(part in {'.git','.pytest_cache','__pycache__','.venv','generated-figures'} for part in rel.parts):continue
            if file.suffix in {'.pyc','.zip'}:continue
            z.write(file,Path('ppl-hcg-quiz')/rel)
    with zipfile.ZipFile(output) as z:
        assert z.testzip() is None
        assert 'ppl-hcg-quiz/ppl-hcg-quiz.php' in z.namelist()
        print(f'{output}: {len(z.namelist())} files, {output.stat().st_size:,} bytes')
    return output

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path);args=parser.parse_args();build(args.output)

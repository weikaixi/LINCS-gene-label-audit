"""Replay all aggregate calculations locally and compare with distributed files.

Usage from any directory:
  python -B -I path/to/scripts/run_all.py --out a_new_directory
No network, package installations, environment secrets or edits to historical inputs.
"""
import argparse,sys,subprocess,csv,json,hashlib
from pathlib import Path
base=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--out',required=True,type=Path)
    ap.add_argument('--expected',type=Path,default=base/'outputs',
                    help='Folder that holds the comparison CSVs and checks.json.')
    args=ap.parse_args();out=args.out.resolve()
    if sys.version_info<(3,10) or not __debug__:ap.error('Use Python 3.10+ without -O')
    if out.exists():ap.error('Destination already exists. Use a new directory.')
    if out.is_relative_to(base/'outputs') or out.is_relative_to(base/'inputs'):ap.error('Choose an output outside original data.')
    sys.path.insert(0,str(base/'scripts'))
    from tables import make
    msg=make(out)
    expected=args.expected.resolve()
    def files(p):return {q.name:q for q in p.glob('S[0-9][0-9]_*.csv')}
    got=files(out);refs=files(expected)
    if set(refs)!=set(got) or len(got)!=35:raise ValueError('Table sequence')
    matched={};rows=values=0
    for name,p in sorted(got.items()):
        ok=sha(p)==sha(refs[name]);matched[name]={'sha256':sha(p),'byte_match':ok}
        if not ok:raise ValueError('File mismatch '+name)
        with p.open(encoding='utf-8-sig',newline='') as f:hdr,*arr=csv.reader(f)
        rows+=len(arr);values+=len(hdr)*len(arr)
    if [rows,values]!=[11772,72283]:raise ValueError('Missing table records')
    if json.loads((expected/'checks.json').read_bytes())!=msg:raise ValueError('Summary changed')
    mp=Path(__file__).parent
    q=subprocess.run([sys.executable,'-I','-B',str(mp/'check_integer.py'),str(out)],capture_output=True,text=True)
    if q.returncode:raise ValueError(q.stderr)
    print(q.stdout.rstrip())
    z=dict(scope='Offline table reproducibility. Use verify_sources.py for source analysis.',version=sys.version.split()[0],csv_count=len(got),rows=rows,body_cells=values,core_summary_equal=True,tests='20 constructed checks and independent count calculations',files=matched,analysis_sha256={p.name:sha(p) for p in (mp/'tables.py',mp/'audit.py',mp/'test_audit.py',mp/'check_integer.py')})
    with (out/'replay_report.json').open('x',encoding='utf-8') as fp:json.dump(z,fp,indent=2,sort_keys=True)
    print('All numbered tables match byte for byte.')
if __name__=='__main__':run()

"""Execute fixed existing producers, separate public analysts, and private checks."""
from pathlib import Path
import argparse,concurrent.futures,json,os,subprocess,time
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument('--prepared',required=True)
p.add_argument('--census',required=True)
p.add_argument('--output',required=True)
p.add_argument('--opendp')
p.add_argument('--allow-contrib',choices=['yes'])
a=p.parse_args();prepared=Path(a.prepared).resolve();out=Path(a.output).resolve()
if out.exists():raise SystemExit('Output must be new.')
out.mkdir(parents=True);(out/'logs').mkdir();base=Path(__file__).resolve().parent
census=Path(a.census).resolve()
def call(arguments,name,timeout=300):
 with (out/'logs'/f'{name}.log').open('w') as log:
  try:return subprocess.run(['Rscript','--vanilla',*map(str,arguments)],stdout=log,stderr=subprocess.STDOUT,timeout=timeout).returncode
  except subprocess.TimeoutExpired:return 124

def candidate(job):
 method,k=job;name=f'{method}-k{k}';cell=out/name
 status=call([base/'produce.R',prepared/'source.rds',method,k,cell],name+'-producer',240)
 if status==124:
  return dict(method=method,k=k,L=2,C=1,status='resource_limit',reason='External 240-second process budget',seconds=240)
 if status!=0:raise RuntimeError(f'{name} producer failed; inspect logs.')
 row=pd.read_csv(cell/'producer.csv').iloc[0].to_dict()
 if row['status']=='produced':
  for arguments,stage in [([base/'public.R',cell/'release.rds',prepared/'queries.rds',cell/'public-analysis'],'analyst'),
   ([base/'verify.R',prepared/'source.rds',cell/'PRIVATE-bundle.rds',prepared/'truth.rds',cell/'public-analysis/analysis.rds',census,cell/'private-verification'],'verification')]:
   code=call(arguments,name+'-'+stage,300)
   if code:raise RuntimeError(f'{name} {stage} failed with {code}; retain evidence.')
  checks=pd.read_csv(cell/'private-verification/checks.csv').iloc[0].to_dict()
  row.update(checks);row['status']='verified'
  answers=pd.read_csv(cell/'public-analysis/answers.csv');answers['method']=method;answers['k']=k
  truth=pd.read_csv(cell/'private-verification/source-checked-answers.csv')[['query','original']]
  answers=answers.merge(truth,on='query',validate='one_to_one')
  answers.to_csv(cell/'verified-answers.csv',index=False)
 return row

jobs=[(method,k) for k in [5,10] for method in ['recurrent','adaptive','mdav','fixed30']]
rows=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
 for row in pool.map(candidate,jobs):
  rows.append(row);pd.DataFrame(rows).to_csv(out/'runs.csv',index=False)
  print(row['method'],row['k'],row['status'],flush=True)
answer_files=list(out.glob('*/verified-answers.csv'))
if answer_files:pd.concat([pd.read_csv(f) for f in answer_files]).to_csv(out/'answers.csv',index=False)
if a.opendp:
 if a.allow_contrib!='yes':raise RuntimeError('Explicit --allow-contrib yes is required for actual OpenDP.')
 code=call([base/'dp.R',prepared/'truth.rds',Path(a.opendp).resolve(),out/'dp','yes'],'dp-producer',120)
 if code:raise RuntimeError('Actual DP backend failed; no substitute noise used.')
 for q in [4,8]:
  if call([base/'public.R',out/f'dp/dp{q}.rds',prepared/'queries.rds',out/f'dp/public-{q}'],f'dp{q}-analyst'):
   raise RuntimeError('DP public analyst failed.')
print('Fixed customer-history candidates and actual alternatives completed.',flush=True)

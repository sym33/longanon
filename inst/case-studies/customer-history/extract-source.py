"""Project a separately obtained UCI workbook; no network and no source sampling."""
import argparse, hashlib, json, re
from pathlib import Path
import pandas as pd

parser=argparse.ArgumentParser()
parser.add_argument('--input',required=True)
parser.add_argument('--output',required=True)
args=parser.parse_args()
out=Path(args.output)
if out.exists(): raise SystemExit('Output must be new.')
out.mkdir(parents=True)
d=pd.read_excel(args.input,engine='openpyxl')
d['_source_order']=range(len(d))
codes=d.InvoiceNo.astype(str).str.strip()
label=codes.map(lambda x:'purchase' if re.fullmatch(r'[0-9]+',x) else
                'cancellation' if re.fullmatch(r'[Cc][0-9]+',x) else None)
dates=pd.to_datetime(d.InvoiceDate,errors='coerce')
valid_id=d.CustomerID.notna()
valid_date=dates.notna()
supported=label.notna()
z=pd.DataFrame({'customer':d.CustomerID,'invoice':codes,'date':dates,
                'value':label,'source_order':d._source_order})
z=z[valid_id&valid_date&supported].copy()
time_counts=z.groupby(['customer','invoice']).date.nunique()
assert not z.groupby(['customer','invoice']).value.nunique().gt(1).any(), 'Inconsistent invoice labels.'
z=z.sort_values(['customer','invoice','date','source_order'],kind='stable')
z=z.drop_duplicates(['customer','invoice'],keep='first')
z=z.sort_values(['customer','date','source_order'],kind='stable')
first=z.groupby('customer').date.min()
eligible=first[(first>=pd.Timestamp('2010-12-01'))&(first<pd.Timestamp('2011-01-01'))].index
z=z[z.customer.isin(eligible)].copy()
z['time']=(z.date-z.customer.map(first)).dt.total_seconds()/86400
before_horizon=len(z)
z=z[(z.time>=0)&(z.time<300)].copy()
accounts=sorted(eligible)
aliases={v:f'account{i+1:05d}' for i,v in enumerate(accounts)}
z['id']=z.customer.map(aliases)
assert set(z.id)==set(aliases.values())
z[['id','time','value']].to_csv(out/'events.csv',index=False,float_format='%.17g')
pd.DataFrame({'id':list(aliases.values()),'sensitive':'not_assessed'}).to_csv(out/'subjects.csv',index=False)
pd.DataFrame({'customer':accounts,'id':list(aliases.values())}).to_csv(out/'PRIVATE-account-map.csv',index=False)
per=z.groupby('id').agg(events=('time','size'),span=('time','max'))
per['distinct_times']=z.groupby('id').time.nunique()
per.to_csv(out/'PRIVATE-account-features.csv')
quantiles=[0,.25,.5,.75,.9,1]
summary=[]
for name in ['events','span','distinct_times']:
 for q,v in per[name].quantile(quantiles).items():summary.append({'metric':name,'quantile':q,'value':float(v)})
pd.DataFrame(summary).to_csv(out/'cohort-distribution.csv',index=False)
record={'source_doi':'10.24432/C5BW33','licence':'CC BY 4.0',
 'xlsx_sha256':hashlib.sha256(Path(args.input).read_bytes()).hexdigest(),
 'source_line_items':len(d),'missing_customer_id_lines':int((~valid_id).sum()),
 'invalid_date_lines':int((~valid_date).sum()),'unsupported_code_lines':int((~supported).sum()),
 'invoice_groups_with_multiple_times':int((time_counts>1).sum()),
 'invoice_time_rule':'Earliest recorded line timestamp of each customer/invoice; first source row breaks exact ties.',
 'all_supported_identified_invoices':int(len(d[valid_id&valid_date&supported].drop_duplicates(['CustomerID','InvoiceNo']))),
 'accounts':len(accounts),'cohort_invoices_before_horizon':before_horizon,
 'projected_events':len(z),'purchase_events':int((z.value=='purchase').sum()),
 'cancellation_events':int((z.value=='cancellation').sum()),
 'one_event_accounts':int((per.events==1).sum()),'accounts_with_tied_times':int((per.events>per.distinct_times).sum()),
 'entry_start':'2010-12-01','entry_end_exclusive':'2011-01-01','horizon_exclusive':300,
 'time_unit':'recorded_calendar_days','clock':'since original first supported recorded invoice',
 'timezone':'Unzoned source timestamps; differences are recorded-calendar days, not certified physical elapsed time.',
 'scope':'Projected invoices at this retailer only; no goods-return, causal, churn or natural-person identity claim.'}
(out/'source-record.json').write_text(json.dumps(record,indent=2)+'\n')
print(json.dumps(record,indent=2))

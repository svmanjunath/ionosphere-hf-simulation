import re, pandas as pd, numpy as np, glob, io
rows=[]
for f in sorted(glob.glob('/mnt/user-data/attachments/*/*data_for_validation.txt')):
    txt=[l for l in open(f) if re.match(r'^\d{4}-\d\d-\d\dT[\d:.]+Z\s+-?\d+\s+[\d.]+\s+\S+\s*$',l)]
    df=pd.read_csv(io.StringIO(''.join(txt)),sep=r'\s+',header=None,names=['t','cs','fo','qd'],dtype={'qd':str})
    rows.append(df)
d=pd.concat(rows,ignore_index=True)
d['t']=pd.to_datetime(d['t'],utc=True); d=d.sort_values('t').drop_duplicates('t')
print(len(d), d.t.min(), d.t.max()); print(d.cs.describe()); print(d.fo.describe()); print(d.qd.value_counts().head())
print((d.cs==0).mean(), (d.cs==999).mean(), (d.cs>=50).mean())
d['ym']=d.t.dt.to_period('M'); print(d.groupby('ym').size().to_string())
d.to_pickle('alpena.pkl')

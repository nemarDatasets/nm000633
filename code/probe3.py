import numpy as np, pandas as pd, os, json, zipfile
O='/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261001/work/open500'
H=O+'/src-literature-101/_x/Code_Lepeu_and_al_2024.zip.d/Code_Notebook/In_Vivo_human/Human_data'
x=pd.ExcelFile(H+'/EL003_labels.xlsx'); print('SHEETS',x.sheet_names)
for s in x.sheet_names:
    df=x.parse(s); print('SHEET',s,df.shape,list(df.columns)); print(df.head(3).to_string()[:800])
c=pd.read_csv(H+'/EL003_con_trial.csv'); print('CON',c.shape,list(c.columns))
for k in c.columns: print('  ',k,c[k].nunique(),sorted(c[k].dropna().unique())[:12] if c[k].nunique()<40 else (c[k].min(),c[k].max()))
print('per Num rows', c.groupby('Num').size().describe().to_dict())
print('Num range', c.Num.min(), c.Num.max(), 'chan range', c.Chan.min(), c.Chan.max())
t=c[c.Chan==c.Chan.min()].sort_values('Num'); print(t[['Num','Stim','Int','Condition','Block','Sleep','d']].head(10).to_string())
print('cols with date-like', [k for k in c.columns if 'ate' in k])
import glob
for nb in glob.glob(H+'/../*.ipynb'):
    d=json.load(open(nb))
    for cc in d['cells']:
        s=''.join(cc['source'])
        if 'def load_data' in s: print('LOADDATA', s[:2500])
S=O+'/src-literature-180/_x/source_data.zip.d/source_data'
for f in ['FIG1/NP35_B2_0_vars.npz','FIG1/NP66_B2_1_vars.npz','S_1/source_dat.npz','FIG6/ex_lfp.npz','FIG1/sample_ieds_lfp_vars.npz','FIG1/all_ieds_sample_vars.npz','ED_8/ex_traces.npz']:
    try:
        z=np.load(S+'/'+f,allow_pickle=False); print('NPZ',f,{k:(z[k].shape,str(z[k].dtype)) for k in z.files})
    except Exception as e: print('NPZ',f,'ERR',e)
print('PROBE3_DONE')

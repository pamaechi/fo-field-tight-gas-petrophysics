"""Run with Python, pandas and numpy. Supply the F-O project folder as argument.
No raw data are written. Output is a per-well sensitivity summary.
"""
from pathlib import Path
import sys,csv
import numpy as np
import pandas as pd
def compare(p):
    def unique(pattern):
        matches = list(p.glob(pattern))
        if len(matches) != 1:
            raise ValueError(f"Expected one file matching {pattern}, found {len(matches)}")
        return matches[0]
    def rows(n):
        with unique('IP*pack*/**/'+n+'.csv').open(encoding='utf-8-sig') as stream:
            return list(csv.DictReader(stream))
    results=[]
    D=pd.DataFrame(rows('capillary_pressure_for_IP')); D=D[D.USED_IN_FIT=='True'].copy()
    for k in 'sw J k_md phi pc_lab_psi sigcos_lab'.split():D[k]=D[k].astype(float)
    D['j']=.2166*D.pc_lab_psi/D.sigcos_lab*np.sqrt(D.k_md/D.phi)
    if not np.allclose(D.j,D.J): raise ValueError('Inconsistent J values')
    D=D[D.sw.between(.02,.98,inclusive='neither')&(D.j>0)].copy()
    D['x']=np.log10(D.j);D['y']=np.log10(D.sw)
    T=D.groupby(['sample',(D.x*4).round()])[['x','y']].mean()
    B,A=np.polyfit(T.x,T.y,1)
    for r in rows('IP_parameters_per_well'):
        w=r['well'];kb={'F-O4':21,'F-R1':30}.get(w,float(r['datum_m_above_MSL']))
        t,h,cut=map(float,[r['window_top_mMD'],r['window_base_mMD'],r['phi_cutoff']])
        s=pd.read_csv(unique('F-O_com*/**/'+w+'_composite_v7.csv'),index_col=0).loc[t:min(h,3797+kb)]
        if not len(s):continue
        v=s[(s.index<3792+kb)&(s.VSH_GR<.4)&(s.PHIT>.05)].dropna(subset=['SW','PERM','SW_WS_SCAL'])
        q=v.dropna(subset=['PERM_RT'])
        if len(v)!=len(q): raise ValueError(f'Missing PERM_RT in {w}')
        out=dict(well=w,n=len(q))
        for key in ['PERM','PERM_RT']:
            k=q[key]
            y=np.minimum(1,10**A*(.2166*1.024*(3797+kb-q.index.to_numpy())/35*np.sqrt(k.clip(lower=.0001)/q.PHIT))**B)
            out[key+'_Sw']=y.median()
            out[key+'_SCAL']=abs(y-q.SW_WS_SCAL).median()
            out[key+'_water']=abs(y-q.SW).median()
            if key=='PERM':
                out['FWL_shift']=np.minimum(1,10**A*(.2166*1.024*(3812+kb-q.index.to_numpy())/35*np.sqrt(k.clip(lower=.0001)/q.PHIT))**B).median()-y.median()
        u=s[(s.VSH_GR<=.4)&(s.SW<=.65)&s.PHIT.notna()]
        l=u.dropna(subset=['PERM','PERM_RT'])
        out['eligible']=len(u)
        out['matched']=len(l)
        for key,m in [('phi',l.PHIT>=cut),('PERM',l.PERM>=.1),('PERM_RT',l.PERM_RT>=.1)]:
            out[key+'_pay']=m.sum()*.1524
            out[key+'_HCPV']=(l.PHIT*(1-l.SW))[m].sum()*.1524
        results.append(out)
    if len(results)!=7: raise ValueError('Expected seven gas-leg wells')
    return pd.DataFrame(results)
if __name__=='__main__':
    print(compare(Path(sys.argv[1])).to_string(index=False))


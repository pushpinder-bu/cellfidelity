#!/usr/bin/env python3
"""
Does scoring bulk fidelity on a marker panel beat scoring on the whole
transcriptome?

The control that matters: random gene sets of the SAME SIZE and the SAME
EXPRESSION DECILES as the panel.  Without it, any small panel looks
impressive, because a correlation over 11 or 44 genes behaves nothing like
one over 15,000.

Writes geneset_control_draws.csv (every draw) + geneset_control.csv.
"""
import pandas as pd, numpy as np, os
from scipy.stats import spearmanr
from itertools import combinations

H=os.path.expanduser('~')
OUT='results/private/bulk_gse184143'
c=pd.read_csv(f'{H}/mnt/GSE184143/GSE184143_counts.csv.gz',index_col=0)
c=c[~c.index.duplicated(keep='first')]
g=pd.read_csv(f'{OUT}/groups.tsv',sep='\t',index_col=0)['group']
c=c[g.index]; cpm=c/c.sum(axis=0)*1e6
keep=(cpm>=1).sum(axis=1)>=3
L=np.log2(cpm[keep]+1)

def ratio(genes,e,p):
    sub=L.loc[[x for x in genes if x in L.index]]
    if len(sub)<5: return np.nan
    rho,_=spearmanr(sub.values)
    D=pd.DataFrame(1-np.atleast_2d(rho),index=sub.columns,columns=sub.columns)
    def med(a_,b_):
        v=[D.loc[a,b] for a,b in combinations(D.index,2) if {g[a],g[b]}=={a_,b_}]
        return float(np.median(v))
    nb=med('primary_ped','primary_adult')
    return med(e,p)/nb if nb>0 else np.nan

APRIORI = "SFTPC SFTPB SFTPA1 SFTPA2 SFTPD NAPSA LAMP3 ABCA3 SLC34A2 PGC CTSH".split()
WIDE = APRIORI + "SOX2 SOX9 FOXA2 CEBPA ETV5 AGER PDPN CAV1 HOPX CLIC5 SPOCK2 MKI67 TOP2A CCNB1 CDK1 PCNA".split()
CONTAM = """SFTPC SFTPB SFTPA1 SFTPA2 SFTPD NAPSA LAMP3 ABCA3 SLC34A2 PGC CTSH
CEBPA ETV5 NKX2.1 FOXA2 SOX9 HOPX AGER PDPN CLIC5 MKI67 TOP2A CCNB1 CDK1
HMGA2 LIN28B ZFP42 SOX11 GPC3 MDK CRABP2 CLDN6 COL2A1 LGR5 WIF1 NOTUM
TFAP2B PHOX2B FOXC1 OSR1 DIO2 STRA8 FZD9 SLC1A3""".split()
SETS={'a priori AT2 markers':APRIORI,'a priori AT2 + TF + AT1 + prolif':WIDE,
      'panel picked off this dataset':CONTAM}
PAIRS=[('iAT2_3D','primary_ped'),('iAT2_3D','primary_adult'),
       ('iAT2_ALI','primary_ped'),('iAT2_ALI','primary_adult')]

rng=np.random.default_rng(11)
dec=pd.qcut(L.mean(axis=1),10,labels=False,duplicates='drop')
def matched(target):
    tg=[x for x in target if x in L.index]; out=[]
    for d,n in pd.Series([dec[x] for x in tg]).value_counts().items():
        pool=dec[dec==d].index
        out+=list(rng.choice(pool,size=min(n,len(pool)),replace=False))
    return out

rows,draws=[],[]
for e,p in PAIRS:
    rows.append({'set':'ALL expressed genes','n':len(L),'engineered':e,'primary':p,
                 'ratio':ratio(L.index,e,p),'pctile_vs_random':np.nan})
for name,gs in SETS.items():
    n=len([x for x in gs if x in L.index])
    D={pr:[] for pr in PAIRS}
    for _ in range(1000):
        rs=matched(gs)
        for pr in PAIRS: D[pr].append(ratio(rs,*pr))
    for e,p in PAIRS:
        a=np.array(D[(e,p)]); a=a[~np.isnan(a)]
        r=ratio(gs,e,p)
        rows.append({'set':name,'n':n,'engineered':e,'primary':p,'ratio':r,
                     'random_median':np.median(a),'random_p5':np.percentile(a,5),
                     'random_p95':np.percentile(a,95),
                     'pctile_vs_random':100*(a<r).mean()})
        for v in a: draws.append({'set':name,'n':n,'engineered':e,'primary':p,'ratio':v})
pd.DataFrame(rows).to_csv(f'{OUT}/geneset_control.csv',index=False)
pd.DataFrame(draws).to_csv(f'{OUT}/geneset_control_draws.csv',index=False)
print(pd.DataFrame(rows).round(2).to_string(index=False))
print('\nwrote geneset_control.csv + geneset_control_draws.csv')

from pathlib import Path
import pandas as pd,numpy as np
R=Path(__file__).parent
a=pd.read_csv(R/'Chen_stocks.csv')
b=pd.read_csv(R/'Chen_changes.csv')
m=pd.read_csv(R/'Chen_transition_matrices.csv')
stock=a.set_index(['scenario','year','subregion','land_class']).area_ha
maxdiff=0
for r in b.itertuples(index=False):
 start=stock.loc[('Baseline' if r.start==2015 else r.scenario,r.start,r.subregion,r.land_class)]
 end=stock.loc[(r.scenario,r.end,r.subregion,r.land_class)]
 maxdiff=max(maxdiff,abs(end-start-r.net_ha))
assert maxdiff<1e-6
idx=['scenario','start','end','subregion']
no_diag=m[m.origin!=m.destination]
gain=no_diag.groupby(idx+['destination']).area_ha.sum()
loss=no_diag.groupby(idx+['origin']).area_ha.sum()
maxmat=0
for r in b.itertuples(index=False):
 t=(r.scenario,r.start,r.end,r.subregion,r.land_class)
 maxmat=max(maxmat,abs(gain[t]-r.gross_gain_ha),abs(loss[t]-r.gross_loss_ha))
assert maxmat<1e-6
print('Independent CSV stock differences:',len(b),'max residual ha',maxdiff)
print('Independent matrix marginal checks:',len(b)*2,'max residual ha',maxmat)
print('Maximum 10x10 vs 20x20 net area difference ha:',(b.net_ha-b.net_boundary20_ha).abs().max())
primary=b.query("scenario!='SSP4_RCP34' and subregion!='Uganda' and start==2020 and end==2050")
print(primary.groupby('land_class').net_ha.agg(n='count',zeros=lambda x:(x==0).sum()).to_string())

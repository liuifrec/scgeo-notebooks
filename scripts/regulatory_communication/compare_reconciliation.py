"""Compare versioned paired results without rewriting historical artifacts."""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd


def compare(previous,current,output):
    old,new,out=map(lambda p:Path(p).resolve(),(previous,current,output));out.mkdir(parents=True,exist_ok=True)
    a=pd.read_csv(old/'tables/communication_summary.csv.gz');b=pd.read_csv(new/'tables/communication_summary.csv.gz')
    keys=['id_cp_interaction','sender_state_id','receiver_state_id']
    comparison=a.merge(b,on=keys,how='outer',suffixes=('_old','_new'),indicator=True,validate='one_to_one')
    comparison['inclusion_change']=comparison['_merge'].astype(str)
    comparison.to_csv(out/'kang_contrast_before_after.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    rows=[]
    for label,frame in [('original',a),('reconciled',b)]:
        for receiver,g in frame.groupby('receiver_state_id'):
            rows.append(dict(run=label,receiver=receiver,candidates=len(g),coverage_eligible=int(g.status.eq('available').sum()),complete_eight_pairs=int(g.n_pairs.eq(8).sum())))
    pd.DataFrame(rows).to_csv(out/'kang_counts_before_after.csv',index=False)
    for label,folder in [('original',old),('reconciled',new)]:
        pd.read_csv(folder/'tables/displayed_communication.csv.gz').assign(run=label).to_csv(out/f'kang_displayed_{label}.csv',index=False)
    changes={}
    for name,join,fields in [('geometry',['state_id'],['geometric_effect','geometry_ci_low','geometry_ci_high']),
                            ('program_summary',['state_id','program'],['paired_delta','ci_low','ci_high']),
                            ('composition',['state_id'],['paired_delta','ci_low','ci_high'])]:
        x=pd.read_csv(old/'tables'/(name+'.csv.gz')).merge(pd.read_csv(new/'tables'/(name+'.csv.gz')),on=join,validate='one_to_one',suffixes=('_old','_new'))
        changes[name]={f:float(np.max(np.abs(x[f+'_old']-x[f+'_new']))) for f in fields}
    (out/'kang_unchanged_estimands.json').write_text(json.dumps(changes,indent=2)+'\n')
    targets=['CPI-SS09B2ACA25','CPI-SS0DC98E54D','CPI-SS0452C6098','CPI-SS00561BBD7']
    bridges=pd.read_csv(new/'tables/cellsign_bridge_audit.csv.gz')
    bridges[bridges.id_cp_interaction.isin(targets)].to_csv(out/'targeted_bridge_audit.csv',index=False)
    print(pd.DataFrame(rows).to_string(index=False))
    print('Geometry/program/composition maximum absolute changes:',changes)
    print('HBEGF eligible donor-pair counts:',b[b.id_cp_interaction.eq(targets[0])].n_pairs.value_counts().to_dict())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ('previous','current','output'):p.add_argument('--'+n,required=True)
    a=p.parse_args();compare(a.previous,a.current,a.output)

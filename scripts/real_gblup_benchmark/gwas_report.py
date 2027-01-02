from pathlib import Path
import pandas as pd

tasks = [int(i) for i in Path('gwas_tasks.txt').read_text().split()]
files = [Path('gwas_results')/str(i) for i in tasks]
missing = [i for i,d in zip(tasks,files) if not (d/'summary.csv').exists()]
assert not missing, missing
plan = pd.read_csv('transfers.csv')[['task','species','source','target','trait','hold']]
results = pd.concat([pd.read_csv(d/'summary.csv') for d in files]).merge(plan,on='task',validate='many_to_one')
results.model = results.model.replace({'M16':'Predictotype'})
models = ['Predictotype','rrBLUP','WeightedGBLUP','FixedSnpGBLUP']
primary = results[results.model.isin(models)]
assert (primary.groupby('task').model.nunique()==4).all()
results.to_csv('gwas_per_transfer.csv',index=False)
cols = ['measured','called','regional','exact','high_ld']
primary.groupby('model')[cols].sum().to_csv('gwas_overall.csv')
primary.groupby(['species','model'])[cols].sum().to_csv('gwas_by_species.csv')
matches = []
for d in files:
    try:
        z = pd.read_csv(d/'matches.csv')
        if len(z):
            matches.append(z)
    except pd.errors.EmptyDataError:
        continue
m = pd.concat(matches).merge(plan,on='task',validate='many_to_one')
m.model = m.model.replace({'M16':'Predictotype'})
sites = m[['species','chromosome','position']].drop_duplicates().sort_values(['species','chromosome','position'])
# Merge nearby measured lead positions across repeated traits and directions.
new = sites.groupby(['species','chromosome']).position.diff().fillna(250001)>250000
sites['region_id'] = new.cumsum()
m = m.merge(sites,on=['species','chromosome','position'],validate='many_to_one')
m.to_csv('gwas_measured_matches.csv',index=False)
summary = []
for model,g in m[m.model.isin(models)].groupby('model'):
    summary.append(dict(model=model,measured_regions=sites.region_id.nunique(),
                        recovered=g.loc[g.region,'region_id'].nunique(),
                        exact=g.loc[g.exact,'region_id'].nunique(),
                        high_ld=g.loc[g.ld,'region_id'].nunique()))
pd.DataFrame(summary).to_csv('gwas_collapsed_regions.csv',index=False)

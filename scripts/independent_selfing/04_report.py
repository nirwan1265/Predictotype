from pathlib import Path
import pandas as pd
paths = sorted(Path('results').glob('*/*/metrics.csv'))
assert len(paths) == 120, len(paths)
results = pd.concat([pd.read_csv(path) for path in paths], ignore_index=True)
assert len(results) == 960 and not results.duplicated(['pair','trait','source','model','rate']).any()
results.to_csv('all_scores.csv',index=False)
results.groupby(['rate','model']).agg(
    scans=('r','size'),mean_r=('r','mean'),recovered=('recovered','sum'),
    unmatched=('unmatched','sum'),actual_FDR=('FDP','mean')).to_csv('summary.csv')

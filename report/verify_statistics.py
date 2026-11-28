from pathlib import Path
import json, sqlite3
import pandas as pd

root = Path(__file__).resolve().parent.parent
d = pd.read_csv(root/'data/processed/model_table.csv')
g = pd.read_csv(root/'data/processed/grid_predictors.csv')
cols = ['bio1_temp_mean_c','bio4_temp_sd_x100','bio8_temp_wettest_quarter_c','bio12_precip_annual_mm','bio13_precip_wettest_month_mm','elevation_m','distance_road_m','distance_waterway_m','distance_settlement_m']+[c for c in d if c.startswith('lc_fraction_')]
out = {'model_counts': d.y.value_counts().to_dict(), 'grid_counts': g.y.value_counts().to_dict(), 'grid_rows': len(g), 'incomplete': int((~g.predictors_complete).sum()), 'unique_cells': bool(d.cell_id.is_unique), 'predictor_count': len((root/'data/processed/predictor_columns.txt').read_text().splitlines())}
out['summaries']={}
for c in cols:
    a,b = d.loc[d.y==1,c], d.loc[d.y==0,c]
    sd = (((len(a)-1)*a.var()+(len(b)-1)*b.var())/(len(a)+len(b)-2))**.5
    out['summaries'][c]={'presence_mean':float(a.mean()),'background_mean':float(b.mean()),'presence_median':float(a.median()),'background_median':float(b.median()),'smd':float((a.mean()-b.mean())/sd)}
r = d[cols].rank().corr()
out['correlations']=[(a,b,round(float(r.loc[a,b]),4)) for i,a in enumerate(cols) for b in cols[i+1:] if abs(r.loc[a,b])>=.65]
con=sqlite3.connect(root/'data/processed/occurrences.gpkg')
out['occurrence_layers']={}
for (name,) in con.execute('SELECT table_name FROM gpkg_contents'):
    out['occurrence_layers'][name]=con.execute('SELECT COUNT(*) FROM "'+name+'"').fetchone()[0]
out['gbif_checks']=con.execute('SELECT inside_lithuania, overlaps_inva, possible_check, COUNT(*) FROM gbif_check GROUP BY 1,2,3').fetchall()
con.close()
print(json.dumps(out,indent=2))

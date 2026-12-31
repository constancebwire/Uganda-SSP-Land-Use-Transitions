"""Numerical provenance of national, regional and sensitivity statements. Requires pandas."""
from pathlib import Path
import pandas as pd,numpy as np,os
D=Path(__file__).resolve().parent
os.chdir(D.parent)
out=[]
def data(f):return pd.read_csv(f+'.csv')
def trace(sec,claim,source,v,u='ha',detail=''):
 if hasattr(v,'to_list'):v=v.to_list()
 if not isinstance(v,(list,tuple)):v=[v]
 out.append([sec,claim,source,detail,u,' | '.join('undefined' if pd.isna(x) else str(x) for x in v)])
st=data('tables/annual_class_area');m=data('tables/concealed_forest_conversion');rr=data('review/regional_checks');a=data('review/annual_diagnostics');g=data('audit/global_f_transition_sensitivity');p=data('audit/paired_model_common_support')
n=m.query("subregion=='Uganda' & start==2020");q=n[n.end==2050]
r=rr.query("subregion!='Uganda'");u=rr.query("subregion=='Uganda'");h=m.query("subregion=='Uganda' & start==2010")
assert len(r)==85 and len(st)==51786
import json;bd=json.load(open('qa/boundary_QA.json'))
trace('2.1 / Fig. 1','Land and overlap','qa/boundary_QA.json + annual_class_area',[bd['analysis_partition_area_km2'],bd['overlap_removed_km2'],st.query('year==2020 & subregion=="Uganda"').area_ha.sum()/100],'km²','partition / removed / terrestrial')
for y in [2010,2020]:
 v=st.query('year==@y & subregion=="Uganda"');trace('3.1 / Fig. 2 / S5',str(y),'annual_class_area',v.area_ha,detail='11,22,33,441,442,55,66')
for end in [2050,2100]:
 v=n[n.end==end]
 for k in ['crop_end_ha','forest_end_ha','forest_net_ha','crop_net_ha','forest_to_crop_event_ha','unique_forest_to_crop_area_ha','endpoint_forest_to_crop_ha']:
  trace('Abstract / 3.1–3.2 / T2 / S6',k,'concealed_forest_conversion',v[k],detail=str(end))
for k in ['managed_net','unmanaged_net','F_ha','F_cells','F_years','first_F_year','H_ha']:
 trace('Abstract / 3.1–3.5 / 4.3 / S7',k,'regional_checks',u[k].fillna('undefined'),'count or year' if k in ['F_cells','F_years','first_F_year'] else 'ha','2020–50')
c=data('tables/cumulative_transition_matrices')
for i in [55,33,442]:
 v=c.query("subregion=='Uganda' & start==2020 & end==2050 & from_code==@i & to_code==441")
 trace('3.1 / 4.2',str(i)+' to 441','cumulative_transition_matrices',v.cumulative_transition_event_ha)
for k in ['crop_gross_gain_event_ha','crop_gross_loss_event_ha','crop_net_ha','crop_gross_turnover_event_ha','crop_offsetting_event_ha','managed_forest_to_crop_event_ha','unmanaged_forest_to_crop_event_ha']:
 trace('Abstract / 3.2 / T3 / Fig. 4 / 4.1',k,'concealed_forest_conversion',q[k])
trace('3.2','Turnover to absolute net','concealed_forest_conversion',q.crop_gross_turnover_event_ha/q.crop_net_ha.abs(),'ratio')
trace('Abstract / 3.2','Change from 2020 crop stock','concealed_forest_conversion',100*q.crop_net_ha/q.crop_start_ha,'%')
for k in ['forest_to_crop_event_ha','managed_forest_to_crop_event_ha','unique_forest_to_crop_area_ha','endpoint_forest_to_crop_ha']:
 trace('3.2 / 3.4',k,'concealed_forest_conversion',h[k],detail='2010–20')
empty=m.query('start==2020 & end==2050').groupby('subregion').crop_gross_turnover_event_ha.max()
trace('3.3 / S1','No turnover, any path','concealed_forest_conversion',list(empty[empty==0].index),'name')
for k in ['Sebei','Madi','Karamoja','Kigezi','Rwenzori','Kampala','Ankole']:
 for col in ['crop_pp','crop_net_ha','unmanaged_net','forest_net','F_ha','H_ha']:
  trace('Abstract / 3.3 / 4 / Figs. 5, S2 / letter',k+' '+col,'regional_checks',r[r.subregion==k][col],'pp' if col=='crop_pp' else 'ha')
v=m.query("subregion=='Sebei' & start==2020 & end==2050")
trace('3.3 / S6','Sebei contraction from crop baseline','concealed_forest_conversion',-100*v.crop_net_ha/v.crop_start_ha,'%')
trace('3.3','Local H sum','regional_checks',r.groupby('scenario').H_ha.sum())
x=a.query("subregion=='Uganda' & scenario==0");y=a.query("subregion=='Uganda' & end_year==2021")
trace('3.4 / S7 / 4.2','Reconstructed events','annual_diagnostics',x.forest_crop,detail='ending 2011 to 2020')
trace('3.4 / S7','First two intervals','annual_diagnostics',100*x.forest_crop.iloc[:2].sum()/x.forest_crop.sum(),'%')
trace('3.4','Annual means','annual_diagnostics',[x.forest_crop.mean(),x.forest_crop.iloc[2:].mean(),q.forest_to_crop_ha_per_year.max()],'ha/year','full history, omit first two, highest 2020–2050')
trace('3.4 / S7','First projected forest to crop','annual_diagnostics',y.forest_crop)
trace('3.4 / S7','First projected all transitions','annual_diagnostics',y.all_change)
for k in ['Uganda','Sebei']:
 v=rr[rr.subregion==k]
 trace('3.4 / S6 / Fig. S7',k+' peak','regional_checks',100*v.loss_peak_share,'%','undefined if zero')
 trace('3.4 / S6 / Fig. S7',k+' peak year','regional_checks',v.loss_peak_year,'year')
for k in ['crop_net_ha','combined_forest_net_ha','unmanaged_forest_net_ha','forest_to_crop_event_ha']:
 trace('3.5 / S4',k,'global_f_transition_sensitivity',g.query("parameterization=='global-f' & subregion=='Uganda' & end==2050")[k])
trace('3.5','SSP1 2100','global_f_transition_sensitivity',g.query("scenario==1 & subregion=='Uganda' & end==2100").crop_net_ha,detail='country-f, global-f')
j=data('audit/global_f_footprint_overlap').query("subregion=='Uganda' & end==2050 & indicator=='forestcrop'")
for k in ['intersection_unique_ha','union_unique_ha','jaccard']:
 trace('Abstract / 3.5 / Fig. 7 / S4 / highlights',k,'global_f_footprint_overlap',j[k].fillna('undefined'),'fraction' if k=='jaccard' else 'ha')
for mod in ['Woodman','Zhang']:
 for kl in ['Forest','Cropland']:
  w=p.query("subregion=='Uganda' & end==2050 & model==@mod & broad_class==@kl")
  for k in ['common_terrestrial_area_ha','initial_area_ha','net_change_ha','pct_change_from_own_2020']:
   trace('3.5 / 4.3 / Fig. S4 / highlights',mod+' '+kl+' '+k,'paired_model_common_support',w[k],'%' if k.startswith('pct') else 'ha')
 trace('3.5',mod+' Kampala forest','paired_model_common_support',p.query("subregion=='Kampala' & end==2050 & model==@mod & broad_class=='Forest'").net_change_ha)
z=data('tables/Zhang_urban_supplement').query("subregion=='Uganda' & start==2020 & end==2050 & wetland_reference=='dominant'")
for k in ['projected_new_urban_footprint_ha','cropland_to_urban_endpoint_ha','urban_gain_wetland_footprint_overlap_ha']:trace('3.5 / 3.7 / S3 / Fig. S1',k,'Zhang_urban_supplement',z[k])
trace('3.5 / S3','Maximum absolute grid gap','Zhang_native_grid_urban_sensitivity',data('audit/Zhang_native_grid_urban_sensitivity').query('subregion=="Uganda" & end==2050').relative_difference_pct.abs().max(),'%')
b=data('national_benchmark/national_regional_benchmark')
for row in b.itertuples():trace('Abstract / 3.6 / 4.2 / S5',row.region+' '+row.broad_class,'national_regional_benchmark',[row.official_net_ha,row.model_net_ha,row.official_pct_change_from_own_2010,row.model_pct_change_from_own_2010],'ha / %','official then model for each measure')
trace('3.6 / S5','National bilateral','matched_endpoint_exchange',data('national_benchmark/matched_endpoint_exchange').net_forest_to_farmland_ha,detail='official then model')
for ref in ['dominant','majority']:
 w=data('tables/wetland_reference_overlap').query('subregion=="Uganda" & start==2020 & end==2050 & wetland_reference==@ref')
 for k in ['reference_footprint_ha','unique_crop_gain_wetland_overlap_ha','pct_reference_footprint_overlapped','pct_unique_crop_gain_overlap']:trace('3.7 / 4.4 / S2 / Fig. S3',ref+' '+k,'wetland_reference_overlap',w[k],'%' if k.startswith('pct') else 'ha')
v=data('tables/UBOS_2024_cooking_stove_context');assert np.allclose(v.traditional_solid_fuel_stove_pct+v.three_stone_or_open_fire_pct,v.traditional_or_open_fire_pct)
trace('3.7 / Fig. 8','Combined stove shares','UBOS Table 11.12 + cooking_stove_context',[26.18+59.51,v.traditional_or_open_fire_pct.min(),v.traditional_or_open_fire_pct.max()],'%','national, Kampala, Karamoja')
trace('3.7','Wood, charcoal','UBOS Tables 11.11 & 11.14',[6593910*100/10223981,2882988*100/10223981],'%','10,223,981 cooking households')
trace('4.4','Hydropower in 2025','https://www.era.go.ug/energy-generated-to-the-national-grid/',89,'%','grid generation')
trace('2.1 / 4.5','20×20, clipped','subregional_area_QA + boundary_sensitivity',[100*(data('tables/subregional_area_QA')['20_subcell_terrestrial_km2']/data('tables/subregional_area_QA').fixed_2020_terrestrial_km2-1).abs().max(),data('audit/boundary_sensitivity').relative_diff_pct.abs().max()],'%','maximum absolute relative differences')
trace('4.5','F clipping sensitivity','exact_weight_metric_sensitivity',data('audit/exact_weight_metric_sensitivity').query("indicator=='forest_to_crop_event_ha'").abs_difference_ha.max())
# Directly derive map indicators from the endpoint account without spatial files.
em=data('tables/endpoint_transition_matrices').query('start==2020 & end==2050 & subregion!="Uganda"')
den=data('tables/subregional_area_QA').set_index('subregion').fixed_2020_terrestrial_km2
for origins,end,focus,loc in [([55],441,'Busoga','3a'),([33],441,'Ankole','3b'),([22],441,'Sebei','3c'),([55],22,'Madi','3d'),([11,33,55,66],441,'Buganda','S9a')]:
 v=em[(em.subregion==focus)&em.from_code.isin(origins)&(em.to_code==end)].groupby('scenario').endpoint_area_ha.sum()/den[focus]
 trace('3.1 / 4.1 / Fig. '+loc,focus+' endpoints','endpoint_transition_matrices + subregional_area_QA',v,'percent of 2020 terrestrial area',str(origins)+' to '+str(end))
pd.DataFrame(out,columns=['article_location','quantity','source','filter_or_order','units','values_default_SSP1_to_SSP5']).fillna('undefined').to_csv(D/'claim_trace.csv',index=False)

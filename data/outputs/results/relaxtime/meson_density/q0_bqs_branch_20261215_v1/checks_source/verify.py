"""Close the 20261215 BQS rerun against immutable old records and fresh remote traces."""
import csv,hashlib,json,math,re,sys
from pathlib import Path
Z=Path(__file__).resolve().parent
T=Z/'traces'
R=Path.cwd()
V=T/'pair_v3'
R0=R/'data/outputs/results/relaxtime/meson_density'
OLD=R0/'q0_charge_pair_20261214_v1'
DOC=R/'docs/analysis/relaxtime/q0_charge_peak_20261214_v1_analysis'
OUT=Z/'checks'
OUT.mkdir(exist_ok=True)
rd=lambda f:json.loads(f.read_text(encoding='utf8'))
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
profiles=('cleymans2006','andronic2018')
keys=('Kplus_over_pi_plus','Kminus_over_pi_minus')
chs=('pi_plus','K_plus','pi_minus','K_minus')
rel=lambda x,y:abs(float(x)/float(y)-1)
close=lambda x,y:math.isclose(float(x),float(y),rel_tol=1e-9,abs_tol=1e-12)
key=lambda p:(p['profile_name'],float(p['sqrt_s_NN_GeV']))
def table(fp):
 rows=list(csv.DictReader(fp.open(encoding='utf-8-sig')))
 result={key(a):a for a in rows}
 assert len(result)==len(rows)
 return result
def out(name,rows):
 with (OUT/(name+'.csv')).open('w',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def masked(r):return r['plus_passed']=='true' and r.get('minus_passed','true')=='true'
def pair(r):return [float(r[k]) for k in keys]
def charge(r):return math.sqrt(r[0]*r[1]),math.sqrt(r[0]/r[1])
def maxabs(r):return max(map(abs,r))
def maxof(rows):return [max(v) for v in zip(*rows)]
def drift(v,w):return [rel(x,y) for x,y in zip(v,w)]
def get(filename):
 value=rd(filename)
 assert value['reason']=='unique_bqs_phase' and value['ok'] and len(value['eligible'])==1
 return value
for name in ('audit3','sensitivity3','reg3','crosscheck','nlaunch3','b2','frozen'):
 assert rd(T/(name+'.done.json'))['exit']==0
summary={'schema':'q0_bqs_check_v1','base':(Z/'HEAD').read_text(encoding='utf-8-sig').strip(),'table_sha256':sha(V/'freezeout_ratios.csv')}
for folder in [V,V/'fine',V/'standard',T/'current_v3']:
 run=rd(folder/'run.json');man=rd(folder/'manifest.json')
 assert run['scan_identity']==man['scan_identity']
 assert all(sha(folder/f)==h for f,h in man['outputs'].items())
 for f in folder.rglob('*.sha256'):
  assert f.read_text().strip()==sha(f.with_suffix(''))
 if 'source_hashes' in run:
  assert run['git_head']==summary['base']
  for x,h in run['source_hashes'].items():
   assert sha(folder/'source_snapshot'/x)==h
   p=Z/'v3'/x
   assert sha(p if p.exists() else R/x)==h,(p,h)
v=rd(V/'run.json')
assert sha(Z/'run_q0_bqs_branch_pair.jl')==v['generator_sha256']
for name in ('fine','standard'):
 assert v[name+'_grid_sha256']==sha(R0/f'freezeout_defaults_20261017_{name}'/'run.json')
a,b,c,o=[table(x/'freezeout_ratios.csv') for x in (V,V/'standard',T/'current_v3',OLD)]
assert len(a)==len(o)==100 and len(b)==96 and len(c)==142 and a.keys()==o.keys()
assert all(masked(r) for df in (a,b,c) for r in df.values())
assert [k for k in a if not masked(o[k])]==[('andronic2018',17.27)]
summary['accepted']={'paired':len(a),'standard_positive':len(b),'current_positive':len(c)}
summary['current_intersection_max_rel']=max(rel(a[j][keys[0]],c[j][keys[0]]) for j in c if j in a)
assert summary['current_intersection_max_rel']<1e-9
summary['standard_vs_fine_max_percent']={n:max(rel(b[j][keys[0]],a[j][keys[0]])*100 for j in b if j[0]==n) for n in profiles}
rows=[];full={};bound={};peakband=[];drifts=[];warn=[]
for j,t in sorted(a.items()):
 n,e=j;u=o[j];p=rd(V/t['point_path'])
 assert p['scan_identity']==v['scan_identity'] and sha(V/t['background_source'])==t['background_source_sha256']
 assert all(t[x]==u[x] or float(t[x])==float(u[x]) for x in ('T_MeV','muB_MeV'))
 ch=p['channels']; assert all(ch[k]['passed'] and len(ch[k]['rows'])==32 for k in chs)
 assert min(k['real'] for k in p['onset'].values())>0
 w={k:int(ch[k]['endpoint_warning_shells']) for k in chs}
 assert all(w[k]==0 for k in chs if k!='K_plus')
 if w['K_plus']:warn.append(w['K_plus'])
 d={k:sum(x['weight']*x['bound'] for x in ch[k]['rows']) for k in chs}
 assert all(close(sum(x['weight']*x['density'] for x in ch[k]['rows']),ch[k]['density_inv_fm3']) for k in chs)
 bound[j]=[d['K_plus']/d['pi_plus'],d['K_minus']/d['pi_minus']]
 new=pair(t);full[j]=new;gn,fn=charge(new);go,fo=charge(pair(u))
 r=dict(profile=n,GeV=e,old_ok=masked(u),now_ok=masked(t),old_warn=int(u['K_plus_endpoint_warning_shells']),warn=w['K_plus'])
 for k in ['muQ_MeV','muS_MeV','background_residual',*keys,*[q+'_density_inv_fm3' for q in chs]]:
  r['old_'+k]=u[k];r[k]=t[k]
 r.update(old_G=go,G=gn,old_F=fo,F=fn,Rplus_bound=bound[j][0],Rminus_bound=bound[j][1])
 if masked(u):
  drifts.append((*drift(new,pair(u)),rel(gn,go),rel(fn,fo)))
 if 6.27<=e<=12.32:
  peakband.append((*drift(new,pair(u)),rel(gn,go),rel(fn,fo)))
 rows.append(r)
assert len(warn)==62 and sum(warn)==195
out('all_100_deltas',rows)
summary.update(warning=[len(warn),sum(warn)],common99_max_rel_Rplus_Rminus_G_F=maxof(drifts),peak34_max_rel_Rplus_Rminus_G_F=maxof(peakband))
summary['peaks']={}
for name in profiles:
 js=sorted([j for j in a if j[0]==name])
 jp=max(js,key=lambda j:full[j][0])
 assert jp==max(js,key=lambda j:bound[j][0]) and jp==max([j for j in js if masked(o[j])],key=lambda j:pair(o[j])[0])
 assert all(full[j1][1]<full[j2][1] for j1,j2 in zip(js,js[1:]))
 assert jp[1]==(9.5 if name==profiles[0] else 9.25)
 summary['peaks'][name]=dict(at=jp[1],old=pair(o[jp])[0],new=full[jp][0],bound=bound[jp][0],change_percent=(full[jp][0]/bound[jp][0]-1)*100)
ints=[]
for iv in csv.DictReader((DOC/'intervals.csv').open(encoding='utf-8-sig')):
 n=iv['profile_name']; e0,e1=float(iv['E0_GeV']),float(iv['E1_GeV'])
 g0,f0=charge(full[n,e0]);g1,f1=charge(full[n,e1]);a0=math.log(g1/g0)/math.log(e1/e0);b0=-math.log(f1/f0)/math.log(e1/e0)
 assert (a0>b0)==(float(iv['a'])>float(iv['b']))
 ints.append(dict(profile=n,E0=e0,E1=e1,a=a0,b=b0,delta_a=a0-float(iv['a']),delta_b=b0-float(iv['b'])))
out('intervals_32',ints)
summary['figure3_max_abs_slope_change']=max(maxabs([r['delta_a'],r['delta_b']]) for r in ints)
assert len(ints)==32 and summary['figure3_max_abs_slope_change']<1e-8
continuity=[];md=[];cand_count=0;curv=[]
for folder in sorted((T/'records3').glob('*_down')):
 up=folder.parent/(folder.name[:-4]+'up')
 u={q['energy']:q for q in map(get,up.glob('*.json'))}
 v0={q['energy']:q for q in map(get,folder.glob('*.json'))}
 assert set(u)==set(v0)
 for e in u:
  x,y=u[e],v0[e]
  for d in [x,y]:
   idx=d['selected_index']-1;t=d['attempts'][idx]
   cand_count+=len(d['attempts'])
   assert not t['candidate']['failed_constraints'] and t['candidate']['hard_constraint_ok']
   assert len(d['checks'])==1 and d['checks'][0]['state']=='accepted'
   curv.append(d['checks'][0]['curvature'])
   md.append([maxabs(t['field']),maxabs(t['charge']),t['candidate']['residual_norm'],t['candidate']['condensate_error_inv_fm3']])
  dx=maxabs([l-r for l,r in zip(x['background']['seed'],y['background']['seed'])])
  dp,dm=drift(pair(x['ratios']),pair(y['ratios']))
  continuity.append(dict(grid=folder.name[:-5],GeV=e,max_abs_solution=dx,rel_Rplus=dp,rel_Rminus=dm))
assert len(continuity)==362 and min(curv)>0
out('directional_362',continuity)
summary['directional_max']=maxof([(r['max_abs_solution'],r['rel_Rplus'],r['rel_Rminus']) for r in continuity])
summary.update(max_field_charge_total_condensate=maxof(md),min_chiral_curvature=min(curv),attempts=cand_count)
assert max(summary['directional_max'])<1e-9 and max(maxof(md))<1e-7
sweep=[];wstats=[];combos={}
for f in (T/'sensitivity3').glob('s*.json'):
 d=rd(f);n,e=d['name'],d['e'];assert len(d['rows'])==6 and d['reason']=='unique_bqs_phase'
 pk=[]
 for row in d['rows']:
  comb=(row['lo'],row['n'])
  assert row['ratios']['plus_passed'] and row['ratios']['minus_passed']
  rp,rm=pair(row['ratios']);pk.append([rp,rm])
  combos.setdefault((n,*comb),[]).append((rp,e))
  w=sum(q['endpoint_warning_shells'] for q in row['channels'].values())
  assert w==int(a[n,e]['K_plus_endpoint_warning_shells'])
  if comb==(1e-5,128):assert max(drift(pk[-1],full[n,e]))<1e-9
  sweep.append(dict(profile=n,GeV=e,omega_lower=comb[0],nodes=comb[1],Rplus=rp,Rminus=rm,warning_shells=w))
 wstats.append((e,*[max(v)/min(v)-1 for v in zip(*pk)]))
assert len(sweep)==600 and len(combos)==12
assert all(max(v)[1]==summary['peaks'][k[0]]['at'] for k,v in combos.items())
out('six_cases',sweep)
summary['omega_peak_spread']=maxof([x[1:] for x in wstats if 6.27<=x[0]<=12.32])
summary['omega_full_spread']=maxof([x[1:] for x in wstats])
assert max(summary['omega_peak_spread'])<1e-8
finite=[rd(f)['g'] for f in (T/'sensitivity3').glob('finite*.json')]
assert len(finite)==12 and all(p['passed'] for p in finite)
summary['finite_q_12_max_q_relative']=max(p['q_relative'] for p in finite)
cross=[rd(f) for f in (T/'adversarial3').glob('*2006_*.json')]+[rd(f) for f in (T/'adversarial3').glob('*2018_*.json')]
assert len(cross)==66 and all(d['reason']=='unique_bqs_phase' and d['ratios']['plus_passed'] and d['ratios']['minus_passed'] for d in cross)
summary['alt_seed_66_max_abs_solution']=max(d['dt'] for d in cross)
assert summary['alt_seed_66_max_abs_solution']<1e-8
summary['tests']=sum(int(t[0]) for t in re.findall(r'\|\s*(\d+)\s+(\d+)\s+\d+\.\ds', (T/'reg3.log').read_text(encoding='utf8',errors='replace')))
assert rd(T/'kernelcheck.done.json')['exit']==0
kr=[];shells=values=0
for j,entry in o.items():
 f=Path(entry['point_path']);f0=rd(OLD/f);f1=rd(T/'kernelcheck'/(j[0]+'_'+f.name))
 assert f0['ratios']['plus_passed']==f1['ratios']['plus_passed'] and f0['ratios']['minus_passed']==f1['ratios']['minus_passed']
 if masked(entry):
  kr.append(drift(pair(f1['ratios']),pair(f0['ratios'])))
  assert all(close(f1['ratios'][k],f0['ratios'][k]) for k in keys)
 for k in chs:
  c0=f0['channels'][k];c1=f1['channels'][k]
  assert all(c0[t]==c1[t] for t in ('passed','reason','endpoint_warning_shells')) and len(c0['rows'])==len(c1['rows'])
  if c0['passed']:
   assert close(c0['density_inv_fm3'],c1['density_inv_fm3'])
   values+=1
   for x,y in zip(c0['rows'],c1['rows']):
    assert all(x[t]==y[t] for t in ('q_inv_fm','weight','root_count','endpoint_warning')) and close(x['density'],y['density'])
    shells+=1
assert (len(kr),values,shells)==(99,398,12736)
summary['unchanged_background_kernel_regression']={'max_rel':maxof(kr),'valid_channels':values,'matched_shells':shells}
summary['archives']={f.name:sha(f) for f in T.glob('*.tar.gz')}
print(json.dumps(summary,indent=2))
(OUT/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf8')


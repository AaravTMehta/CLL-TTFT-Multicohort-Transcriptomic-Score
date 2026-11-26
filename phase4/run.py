import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd,json,sys
from pathlib import Path
from scipy.optimize import minimize
from sklearn.model_selection import StratifiedKFold
P=Path('/mnt/data');O=P/'phase4';G=json.loads((P/'FINAL_REVISED_MANUSCRIPT_CORE_METRICS.json').read_text())['signature']['genes'];G29=[g for g in G if g!='LOC100509457']
def write(n,d): (O/n).write_text(json.dumps(d,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else x.tolist()))
def fit(X,t,e,pen):
 X=np.asarray(X,float);t=np.asarray(t);e=np.asarray(e,bool);n,p=X.shape;times=np.unique(t[e]);d=np.array([sum((t==v)&e) for v in times]);rows=np.repeat(np.arange(len(times)),d);frac=np.concatenate([np.arange(k)/k for k in d]);W=(t[None,:]>=times[:,None]).astype(float)[rows]-frac[:,None]*((t[None,:]==times[:,None])&e[None,:])[rows];es=X[e].sum(0);penalty=n*pen*X.std(0,ddof=1)**2
 def fun(b):
  z=X@b;shift=z.max();w=np.exp(z-shift);den=W@w;return np.log(den).sum()+len(den)*shift-es@b+.5*np.dot(penalty*b,b),X.T@(w*(W.T@(1/den)))-es+penalty*b
 r=minimize(fun,np.zeros(p),jac=True,method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-7,'maxiter':500});assert np.max(np.abs(fun(r.x)[1]))<1e-3,(r.message,np.max(np.abs(fun(r.x)[1])));return r.x

def ci(t,e,r):
 v=(e[:,None]==1)&((t[:,None]<t[None,:])|((t[:,None]==t[None,:])&(e[None,:]==0)));return float(((r[:,None]>r[None,:])+.5*(r[:,None]==r[None,:]))[v].mean()) if v.any() else np.nan

def scale(X,Y,binary=()):
 mu=X.mean(0);sd=X.std(0);keep=sd>0;mu[list(binary)]=0;sd[list(binary)]=1;return (X[:,keep]-mu[keep])/sd[keep],(Y[:,keep]-mu[keep])/sd[keep],mu,sd,keep

def splits(e,n,seed):return list(StratifiedKFold(n_splits=n,shuffle=True,random_state=seed).split(np.zeros(len(e)),e))
def pick(scores):
 good=[(p,v) for p,v in scores.items() if np.isfinite(v).all()];assert good;best=max(np.mean(v) for p,v in good);return max(p for p,v in good if np.mean(v)>=best-1e-8)
def ranking(X,t,e,genes):
 n,p=X.shape;idx=np.random.default_rng(42).integers(0,n,(150,n));weights=np.array([np.bincount(i,minlength=n) for i in idx],float);avg=weights@X/n;vv=(weights@(X*X)-n*avg**2)/(n-1);pos=np.zeros(p,int);neg=pos.copy();ab=np.zeros(p);ok=0;failed=[]
 for k,i in enumerate(idx):
  j=np.argsort(-vv[k],kind='stable')[:100];z=X[i][:,j];sd=z.std(0);z=(z-z.mean(0))/sd
  try: b=fit(z,t[i],e[i],3.)
  except Exception as ex: failed.append([k,str(ex)]);continue
  pos[j]+=b>1e-8;neg[j]+=b< -1e-8;ab[j]+=np.where(abs(b)>1e-8,abs(b),0);ok+=1
 assert ok>=135,(ok,failed);cnt=pos+neg;freq=cnt/ok;cons=np.maximum(pos,neg)/ok;mean=np.divide(ab,cnt,out=np.zeros(p),where=cnt>0);order=np.lexsort((genes,-mean,-cons,-freq));sel=order[freq[order]>=.2][:30];sel=sel if len(sel)>=10 else order[:10];return sel,ok,failed

def e04():
 A=pd.read_csv(P/'gse39671_X_gene_aligned.tsv.gz',sep='\t',index_col=0);S=pd.read_csv(P/'gse39671_survival_aligned.csv').set_index('patient_id').loc[A.index];X=A.to_numpy();t=S.time_years.to_numpy();e=S.event.to_numpy();genes=A.columns.to_numpy();folds=[]
 for k,(tr,te) in enumerate(splits(e,5,42),1):
  scores={p:[] for p in [.1,.5,1.,3.,5.]};details=[]
  for a,b in splits(e[tr],3,42+k):
   a,b=tr[a],tr[b];j,ok,fail=ranking(X[a],t[a],e[a],genes);z,w,*_=scale(X[a][:,j],X[b][:,j]);details.append({'genes':genes[j].tolist(),'success':ok,'failures':fail})
   for p in scores:
    try: scores[p].append(ci(t[b],e[b],w@fit(z,t[a],e[a],p)))
    except Exception: scores[p].append(float('nan'))
  p=pick(scores);j,ok,fail=ranking(X[tr],t[tr],e[tr],genes);z,w,*_=scale(X[tr][:,j],X[te][:,j]);r=w@fit(z,t[tr],e[tr],p);row={'fold':k,'cindex':ci(t[te],e[te],r),'penalty':p,'genes':genes[j].tolist(),'overlap_with_original':len(set(genes[j])&set(G)),'bootstrap_success':ok,'failures':fail,'inner':details,'tuning':{str(p):[float(v) if np.isfinite(v) else None for v in s] for p,s in scores.items()}};folds.append(row);write('E04_partial.json',folds);print('E04 fold',k,row['cindex'],row['overlap_with_original'],flush=True)
 write('E04_results.json',{'folds':folds,'mean':np.mean([x['cindex'] for x in folds]),'sd':np.std([x['cindex'] for x in folds],ddof=1)})

def data():
 p=pd.read_csv(P/'participants.5m5qqp.tsv',sep='\t').set_index('participant_id');assert p.index.is_unique
 raw=pd.read_csv(P/'cllmap_rnaseq_tpms_full.tsv.gz',sep='\t');ids=raw.columns[2:];assert ids.is_unique
 ex={'CRC-0007','CRC-0011','CRC-0028','CRC-0033','DFCI-5053','JB-0010','GCLL-0136'}
 a=p.loc[p.index.intersection(ids)].copy();a=a.loc[~a.index.isin(ex)&(a.tumor_type=='CLL')&(a.treatment_status_at_samp=='Untreated')&~a.cohort.isin(['UCSD','GCLLSG'])&(a.set_clinical_expression_clusters=='Yes')&((a.set_clinical_genomic_treatment_naive_mcll=='Yes')|(a.set_clinical_genomic_treatment_naive_ucll=='Yes'))];assert len(a)==364,len(a)
 a=a.sort_index();assert a.age_at_reference_sample.notna().all() and a.IGHV_mut.isin(['mutated','unmutated']).all() and a.ffs.isin([0,1]).all() and a.ffs_days.notna().all() and (a.ffs_days>=0).all()
 mat=[];maps=[]
 for g in G29:
  v=raw.loc[raw.Description==g] if g not in ['CXCL8','JCHAIN'] else raw.loc[raw.Name=={'CXCL8':'ENSG00000169429.6','JCHAIN':'ENSG00000132465.6'}[g]]
  assert len(v)==1,(g,len(v));mat.append(v[a.index].to_numpy(float)[0]);maps.append({'gene':g,'ensembl':v.Name.iloc[0],'symbol':v.Description.iloc[0]})
 x=np.array(mat).T;assert np.isfinite(x).all() and (x>=0).all();x=np.log10(1+x);a['age']=a.age_at_reference_sample.astype(float);a['ighv']=(a.IGHV_mut=='unmutated').astype(float);a['sex']=(a.gender=='male').astype(float);assert a.gender.isin(['male','female']).all();a=pd.concat([a,pd.DataFrame(x,index=a.index,columns=G29)],axis=1);write('mapping.json',maps);return a

def runmodels(a,configs):
 tr=a[a.cohort=='ICGC'];te=a[a.cohort=='DFCI'];nh=a[a.cohort=='NHLBI'];t=tr.ffs_days.to_numpy(float);e=tr.ffs.to_numpy(int);u=te.ffs_days.to_numpy(float);v=te.ffs.to_numpy(int);out={};pred={};art={}
 for name,cols in configs.items():
  X=tr[cols].to_numpy(float);Y=te[cols].to_numpy(float);binary=tuple(i for i,g in enumerate(cols) if g in ('ighv','sex'));scores={p:[] for p in [.01,.1,.5,1.,3.,5.]}
  for i,j in splits(e,5,42):
   z,w,*_=scale(X[i],X[j],binary)
   for p in scores:
    try:scores[p].append(ci(t[j],e[j],w@fit(z,t[i],e[i],p)))
    except Exception:scores[p].append(float('nan'))
  p=pick(scores);z,w,mu,sd,keep=scale(X,Y,binary);b=fit(z,t,e,p);r=z@b;s=w@b;times=np.unique(t[e==1]);base=np.cumsum([np.sum((t==q)&(e==1))/np.exp(r[t>=q]).sum() for q in times]);cut=np.median(r);pred[name]={'train':r,'test':s,'nh':((nh[cols].to_numpy()[:,keep]-mu[keep])/sd[keep])@b,'times':times,'base':base};out[name]={'penalty':p,'cv':float(np.mean(scores[p])),'test_cindex':ci(u,v,s),'train_cindex':ci(t,e,r),'threshold':cut,'high':int((s>=cut).sum()),'removed':[c for c,k in zip(cols,keep) if not k],'tuning':{str(p):[float(y) if np.isfinite(y) else None for y in z] for p,z in scores.items()}};art[name]={'columns':cols,'mean':mu,'scale':sd,'keep':keep,'coef':b,'baseline_times_days':times,'baseline_cumulative_hazard':base,'threshold':cut};print(name,out[name]['test_cindex'],flush=True)
 return tr,te,nh,out,pred,art

def bootstrap(t,e,pred):
 idx=np.random.default_rng(20261126).integers(0,len(t),(5000,len(t)));names=list(pred);cs=np.array([[ci(t[i],e[i],pred[n]['test'][i]) for n in names] for i in idx]);ok=np.isfinite(cs).all(1);cs=cs[ok];res={n:np.percentile(cs[:,j],[2.5,97.5]) for j,n in enumerate(names)};d={f'{a}-{b}':{'delta':ci(t,e,pred[a]['test'])-ci(t,e,pred[b]['test']),'ci':np.percentile(cs[:,names.index(a)]-cs[:,names.index(b)],[2.5,97.5])} for a,b in [('combined','clinical'),('molecular','clinical'),('combined','molecular')] if a in names and b in names};return {'ci':res,'differences':d,'valid':int(ok.sum())}

def km(t,e,q,left=False):
 ts=np.unique(t[e==1]);ts=ts[ts<q] if left else ts[ts<=q];return float(np.prod([1-((t==s)&(e==1)).sum()/(t>=s).sum() for s in ts]))
def evaluate(t,e,risk,ph,train_risk=None):
 result={};G=lambda q,left=False:km(t,1-e,q,left);g_event=np.array([G(q,True) for q in t]);supported=[]
 def at(q):
  cases=(t<=q)&(e==1);controls=t>q;g=G(q);w=np.zeros(len(t));w[cases]=1/g_event[cases];w[controls]=1/g;prob=ph(q);auc=(((risk[cases,None]>risk[None,controls])+.5*(risk[cases,None]==risk[None,controls]))*w[cases,None]).sum()/(w[cases].sum()*controls.sum()) if cases.any() and controls.any() else np.nan;bs=np.mean(w*(cases.astype(float)-prob)**2);return cases,controls,g,prob,auc,bs
 for year in (1,3):
  q=365.25*year;cases,controls,g,prob,auc,bs=at(q);v={'cases':int(cases.sum()),'controls':int(controls.sum()),'censored_before_or_at':int((~cases&~controls).sum()),'at_risk':int((t>=q).sum()),'G':g};
  if cases.sum()>=10 and controls.sum()>=10 and g>=.1:
   supported.append(q);v.update(auc=auc,brier=bs,observed=1-km(t,e,q),predicted=float(prob.mean()),calibration_difference=1-km(t,e,q)-prob.mean());
   if train_risk is not None:
    groups=np.digitize(risk,np.quantile(train_risk,[1/3,2/3]));v['calibration_groups']=[{'n':int((groups==j).sum()),'observed':1-km(t[groups==j],e[groups==j],q),'predicted':float(prob[groups==j].mean())} for j in range(3) if (groups==j).any()]
  result[str(year)]=v
 if supported:
  grid=np.linspace(t.min(),max(supported),101);bs=[at(q)[-1] for q in grid];result['integrated_brier']=float(np.trapezoid(bs,grid)/(grid[-1]-grid[0]));result['ibs_grid_days']=[float(grid[0]),float(grid[-1])]
 return result

def e05():
 a=data();main=a[a.ffs_days>0].copy();print('sites',main.groupby('cohort').ffs.agg(['size','sum']).to_dict(),flush=True);assert main.groupby('cohort').size().to_dict()=={'DFCI':98,'ICGC':253,'NHLBI':10};c={'clinical':['age','ighv'],'molecular':G29,'combined':['age','ighv']+G29};tr,te,nh,results,pred,art=runmodels(main,c);t=te.ffs_days.to_numpy(float);e=te.ffs.to_numpy(int);bs=bootstrap(t,e,pred);write('E05_results.json',{'site_counts':main.groupby('cohort').ffs.agg(['size','sum']).to_dict('index'),'models':results,'bootstrap':bs});write('E05_model_artifacts.json',art);pd.DataFrame({n:p['test'] for n,p in pred.items()},index=te.index).assign(time=t,event=e).to_csv(O/'E05_heldout_predictions.csv');ev={}
 for n,p in pred.items():
  def ph(q,p=p):
   i=np.searchsorted(p['times'],q,side='right')-1;h=p['base'][i] if i>=0 else 0;return 1-np.exp(-h*np.exp(p['test']))
  ev[n]=evaluate(t,e,p['test'],ph,p['train']);
  try: ev[n]['calibration_slope']=float(fit(p['test'][:,None],t,e,0)[0])
  except Exception as ex:ev[n]['calibration_slope_error']=str(ex)
 write('E06_results.json',ev)
 zero=a.copy();zero.loc[zero.ffs_days==0,'ffs_days']=1;_,_,_,zr,zp,za=runmodels(zero,c);g27=[g for g in G29 if g not in ['EIF1AY','KDM5D']];_,_,_,sr,sp,sa=runmodels(main,{'molecular27':g27,'combined27':['age','ighv']+g27,'clinical_sex':['age','ighv','sex'],'combined_sex':['age','ighv','sex']+G29});sub={}
 for field in ['gender','IGHV_mut']:
  for val in te[field].unique():
   mask=(te[field]==val).to_numpy();n=mask.sum();ne=e[mask].sum();sub[f'{field}:{val}']={'n':int(n),'events':int(ne),'censored':int(n-ne),'cindex':{k:ci(t[mask],e[mask],p['test'][mask]) for k,p in pred.items()} if n>=20 and ne>=10 and n-ne>=10 else {}}
 def paired_delta(pa,pb):
  ds=np.array([ci(t[i],e[i],pa[i])-ci(t[i],e[i],pb[i]) for i in np.random.default_rng(20261126).integers(0,len(t),(5000,len(t)))]);return {'delta':ci(t,e,pa)-ci(t,e,pb),'ci':np.percentile(ds[np.isfinite(ds)],[2.5,97.5])}
 write('E07_results.json',{'zero_day':zr,'sensitivity':sr,'paired':{'combined27-clinical':paired_delta(sp['combined27']['test'],pred['clinical']['test']),'combined_sex-clinical_sex':paired_delta(sp['combined_sex']['test'],sp['clinical_sex']['test']),'combined27-combined':paired_delta(sp['combined27']['test'],pred['combined']['test'])},'subgroups':sub,'nhlbi_descriptive':{'n':len(nh),'events':int(nh.ffs.sum())},'expression_shift':{g:float((te[g].mean()-tr[g].mean())/tr[g].std()) for g in G29}})
if __name__=='__main__':
 if sys.argv[1]=='e04':e04()
 else:e05()

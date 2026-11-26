import hashlib
from run import *
from scipy.stats import chi2, norm
from statsmodels.duration.hazard_regression import PHReg
from collections import Counter
import platform, scipy, sklearn, statsmodels

def pairci(t,e,r):
 num=den=0
 for i in range(len(t)):
  for j in range(len(t)):
   if e[i] and (t[i]<t[j] or (t[i]==t[j] and not e[j])):
    den+=1;num+=1 if r[i]>r[j] else .5 if r[i]==r[j] else 0
 return num/den,num,den

def association(t,e,r):
 r=np.asarray(r); model=PHReg(t,r[:,None],status=e,ties='efron');fit=model.fit(disp=0);b=float(fit.params[0]);se=float(fit.bse[0]);res=np.asarray(fit.schoenfeld_residuals)[e==1,0];order=np.argsort(t[e==1],kind='stable');res=res[order];rank=np.arange(1,len(res)+1);rank=rank-rank.mean();var=float(fit.cov_params()[0,0]);scaled=len(res)*var*res;ph=float(chi2.sf(np.dot(rank,scaled)**2/(len(res)*var*np.dot(rank,rank)),1));return {'hr':float(np.exp(b)),'ci':np.exp([b-1.95996398454*se,b+1.95996398454*se]),'p':float(2*norm.sf(abs(b/se))),'ph_rank_p':ph,'coef':b}

def lr(t,e,g):
 U=V=0.
 for v in np.unique(t[e==1]):
  at=t>=v;deaths=(t==v)&(e==1);n=at.sum();n1=(at&g).sum();d=deaths.sum();d1=(deaths&g).sum();U+=d1-d*n1/n
  if n>1:V+=d*(n-d)*n1*(n-n1)/(n*n*(n-1))
 return float(chi2.sf(U*U/V,1))
a=data();main=a[a.ffs_days>0];train=main[main.cohort=='ICGC'];test=main[main.cohort=='DFCI'];nh=main[main.cohort=='NHLBI'];samp=pd.read_csv(P/'samples.5m5qqp.tsv',sep='\t');ss=samp[(samp.experimental_strategy=='RNAseq')&samp.participant_id.isin(a.index)];counts=ss.participant_id.value_counts();assert len(counts)==364 and counts.eq(1).all();bio=pd.read_csv(P/'biospecimens.5m5qqp.tsv',sep='\t');join=ss.merge(bio,on=['participant_id','sample_id'],how='left',validate='one_to_one',suffixes=('_sample','_bio')); assert len(join)==364;assert a.prior_treatment_category.eq('Untreated').all();sup=pd.read_excel(P/'NIHMS1882834-supplement-Knisbacher_SuppTable.xlsx',sheet_name=0,header=None,skiprows=4,usecols=[0,1,2,7,10,17,22,23,24,26]);sup=sup.dropna(subset=[0]).set_index(0);assert a.index.isin(sup.index).all();q=sup.loc[a.index];print('supp flags',q[17].value_counts(dropna=False).to_dict(),q[26].value_counts(dropna=False).to_dict());assert not q[17].eq(1).any();assert (q[22].eq(1)|q[23].eq(1)).all();assert q[24].eq(1).all();
assert not set(train.index)&set(test.index);assert len(train)==253 and len(test)==98
pred=pd.read_csv(O/'E05_heldout_predictions.csv',index_col=0);assert pred.index.equals(test.index);assert np.array_equal(pred.event,test.ffs) and np.array_equal(pred.time,test.ffs_days)
art=json.loads((O/'E05_model_artifacts.json').read_text());results=json.loads((O/'E05_results.json').read_text());out={};t=test.ffs_days.to_numpy(float);e=test.ffs.to_numpy(int)
for n,m in art.items():
 X=train[m['columns']].to_numpy();Y=test[m['columns']].to_numpy();k=np.array(m['keep']);mu=np.array(m['mean']);sd=np.array(m['scale']);b=np.array(m['coef']);Z=(X[:,k]-mu[k])/sd[k];W=(Y[:,k]-mu[k])/sd[k];r=W@b;tr=Z@b;assert np.max(abs(r-pred[n]))<1e-12;assert abs(pairci(t,e,r)[0]-results['models'][n]['test_cindex'])<1e-12
 # independently evaluate gradient of objective using statsmodels Efron score
 md=PHReg(train.ffs_days.to_numpy(float),Z,status=train.ffs.to_numpy(int),ties='efron');grad=md.score(b)-len(Z)*results['models'][n]['penalty']*Z.std(0,ddof=1)**2*b;assert max(abs(grad))<1e-3
 rr=(r-tr.mean())/tr.std(ddof=1);g=r>=m['threshold'];out[n]={'cindex_independent_pair_count':pairci(t,e,r),'prediction_max_abs_delta':max(abs(r-pred[n])),'independent_gradient_max':max(abs(grad)),'continuous_hr_per_training_sd':association(t,e,rr),'logrank_p':lr(t,e,g),'binary_hr':association(t,e,g.astype(float)),'nhlbi_cindex':ci(nh.ffs_days.to_numpy(),nh.ffs.to_numpy(),((nh[m['columns']].to_numpy()[:,k]-mu[k])/sd[k])@b)}
# historical model exploratory time horizon estimates using development refit. No absolute-risk clinical claim.
A=pd.read_csv(P/'gse39671_X_gene_aligned.tsv.gz',sep='\t',index_col=0);B=pd.read_csv(P/'gse22762_X_gene_aligned.tsv.gz',sep='\t',index_col=0);T=pd.read_csv(P/'gse39671_survival_aligned.csv').set_index('patient_id').loc[A.index];E=pd.read_csv(P/'gse22762_survival_aligned.csv').set_index('patient_id').loc[B.index];z,w,*_=scale(A[G].to_numpy(),B[G].to_numpy());b=fit(z,T.time_years.to_numpy(),T.event.to_numpy(),1);tr=z@b;r=w@b;times=np.unique(T.time_years[T.event==1].to_numpy()*365.25);tt=T.time_years.to_numpy()*365.25;ee=T.event.to_numpy();base=np.cumsum([np.sum((tt==q)&(ee==1))/np.exp(tr[tt>=q]).sum() for q in times]);
def ph(q):
 i=np.searchsorted(times,q,side='right')-1;h=base[i] if i>=0 else 0;return 1-np.exp(-h*np.exp(r))
hist=evaluate(E.time_years.to_numpy()*365.25,E.event.to_numpy(),r,ph,tr);write('E06_historical_exploratory.json',hist)
# hash raw inputs without publishing patient rows
files=['FINAL_REVISED_MANUSCRIPT_CORE_METRICS.json','gse39671_X_gene_aligned.tsv.gz','gse39671_survival_aligned.csv','gse22762_X_gene_aligned.tsv.gz','gse22762_survival_aligned.csv','participants.5m5qqp.tsv','samples.5m5qqp.tsv','biospecimens.5m5qqp.tsv','treatments.5m5qqp.tsv','cllmap_rnaseq_tpms_full.tsv.gz','NIHMS1882834-supplement-Knisbacher_SuppTable.xlsx','icomut_data.20220413.tsv','scll_icgc_to_cllmap_converter_20220217.tsv']
manifest={f:{'sha256':hashlib.sha256((P/f).read_bytes()).hexdigest(),'bytes':(P/f).stat().st_size} for f in files};write('input_manifest.json',manifest);write('verification.json',{'environment':{'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__,'statsmodels':statsmodels.__version__},'samples':{'unique_rnaseq_records':len(counts),'biospecimen_link_count':int(join.original_material_type.notna().sum()),'biospecimen_material_by_site':pd.crosstab(join.participant_id.map(a.cohort),join.original_material_type).to_dict(),'supplementary_blacklist_count':int(q[17].eq(1).sum()),'supplementary_same_patient_nonblank':int(q[26].notna().sum())},'model_checks':out,'historical_endpoint_caveat':'historical external absolute-risk results exploratory only; endpoint/population differ','enrichment_audit':'Original Notebook 10 calls Enrichr without measured background; September output directional and FDR-filtered; complete gene set libraries and tested-term universe not available locally, so measured-universe BH reanalysis not run. Do not promote original exploratory enrichment into a confirmed biological claim.'});print(json.dumps(out,default=lambda x:x.tolist() if isinstance(x,np.ndarray) else float(x),indent=2));print('historical',hist)

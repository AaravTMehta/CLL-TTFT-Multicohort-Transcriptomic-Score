from run import *
from scipy.stats import norm

def km_ci(t,e,q):
 s=1.;green=0.
 for x in np.unique(t[(e==1)&(t<=q)]):
  d=int(((t==x)&(e==1)).sum());n=int((t>=x).sum());s*=1-d/n
  if n>d:green+=d/(n*(n-d))
 if not 0<s<1:return {'observed':1-s,'ci':None,'note':'Boundary estimate; no log-log Greenwood interval'}
 se=np.sqrt(green)/abs(np.log(s));ll=np.log(-np.log(s));z=norm.ppf(.975);lo=np.exp(-np.exp(ll+z*se));hi=np.exp(-np.exp(ll-z*se));return {'observed':1-s,'ci':[1-hi,1-lo]}
a=data();tr=a[(a.cohort=='ICGC')&(a.ffs_days>0)];te=a[(a.cohort=='DFCI')&(a.ffs_days>0)];t=te.ffs_days.to_numpy();e=te.ffs.to_numpy();art=json.loads((O/'E05_model_artifacts.json').read_text());out={}
for n,m in art.items():
 k=np.array(m['keep']);mu=np.array(m['mean']);sd=np.array(m['scale']);b=np.array(m['coef']);r=((te[m['columns']].to_numpy()[:,k]-mu[k])/sd[k])@b;rt=((tr[m['columns']].to_numpy()[:,k]-mu[k])/sd[k])@b;grp=np.digitize(r,np.quantile(rt,[1/3,2/3]));out[n]={}
 for yr in (1,3):
  q=yr*365.25;out[n][str(yr)]={'overall':km_ci(t,e,q),'groups':[{'group':i,'n':int((grp==i).sum()),**km_ci(t[grp==i],e[grp==i],q)} for i in range(3) if (grp==i).any()]}
write('E06_calibration_uncertainty.json',out)

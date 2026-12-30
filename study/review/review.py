"""Specificity of the shape modulation against detector and profile effects."""
from tilt import *
import warnings
rate=D['ac_rate'];f=D['fov']-1;G=D['gate0']/8
controls={
 'intercept':np.zeros((k,0)),
 'fov_rate':np.c_[f,rate,rate*f],
 'smear':np.c_[f,rate,f*rate,rate**2,f*rate**2,G,G*rate],
 'full':np.c_[f,rate,f*rate,rate**2,f*rate**2,G,G*rate,np.eye(7)[D['ccd_row'].astype(int)-1,1:],D['time']/365,D['bg']/50],
}
def main():
 rows=[];trial=[];rng=np.random.default_rng(311699918)
 flips=rng.choice([-1.,1.],size=(max(g)+1,20000))[g]
 for L,J in [(3,2),(4,3),(5,4),(2,2)]:
  left=moments('A',L,J);right=moments('D',L,J);name=f'{2*L+1}x{2*J+1}'
  for series,w in [('D-ABC',right-left),('D',right),('ABC',left)]:
   valid=np.sum(np.isfinite(w[:,:,0]),axis=1)>=4
   with warnings.catch_warnings():
    warnings.simplefilter('ignore',RuntimeWarning);Y=np.nanmedian(w,axis=1)
   for regime,extra in controls.items():
    for selection,m in [('clean',mask),('F1',mask&(f==0)),('F2',mask&(f==1)),('before',mask&(D['time']<0)),('after',mask&(D['time']>=0)),('wide',mask&(abs(D['ac'])>1.77)&(abs(D['al'])>.6)),('ungated',D['gate0']==8)]:
     if selection!='clean' and (regime!='smear' or series!='D-ABC'):continue
     m=m&valid
     for j,key in enumerate(['varAL','cross','varAC']):
      out=summary(Y[:,j],m,extra)
      rows.append(dict(window=name,series=series,model=regime,subset=selection,variable=key,**out))
     if regime not in ['smear','full'] or selection!='clean' or series!='D-ABC': continue
     # Null includes the other angle and all nuisance terms. For each window keep the cluster signs shared.
     X=np.c_[Z[m,0:2],extra[m]];q=np.linalg.qr(X,mode='reduced')[0];res=lambda y:y-q@(q.T@y)
     y0=res(Y[m,1]);x=res(Z[m,2]);s0=x@y0/np.sqrt((x@x)*(y0@y0))
     boot=res(y0[:,None]*flips[m]);sim=x@boot/np.sqrt((x@x)*np.sum(boot**2,axis=0))
     trial.append((name,regime,s0,sim))
 save('detector.csv',rows)
 null=np.max(np.stack([abs(t[3])for t in trial]),axis=0)
 save('block_check.csv',[dict(window=n,model=v,partial_r=r,n_shuffle=len(z),p_local=(1+(abs(z)>=abs(r)).sum())/(1+len(z)),p_max8=(1+(null>=abs(r)).sum())/(1+len(z)))for n,v,r,z in trial])
if __name__=='__main__':main()

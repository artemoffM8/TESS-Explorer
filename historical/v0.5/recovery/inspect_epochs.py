"""Exploratory post-hoc diagnostic on the failed epochs only. Does not change the pre-specified recovery counts."""
from run import *
def main():
    ms=verify();inputs=pull(ms)
    arrays={m['tic']:a for m,a in zip(ms,inputs)}
    out=[]
    for row in read(R/'trials.csv'):
        if row['period_ok']!='1' or row['recovered']=='1':continue
        p=float(row['recovered_d']);e=float(row['reported_epoch_btjd'])
        tic=row['tic'];a=arrays[tic]
        d=float(row['input_depth']);true=float(row['input_epoch_btjd'])
        delta=e-true-P*.503
        secondary=abs((delta+p/2)%p-p/2)*1440
        t=a['TIME'];y=a['KSPSAP_FLUX']*(1-d*shape(t,true))
        ok=np.isfinite(t)&np.isfinite(y)&((a['QUALITY']&24319)==0)
        t=t[ok];y=y[ok]/np.median(y[ok])-1
        det=y.copy()
        for q in np.split(np.arange(len(t)),np.flatnonzero(np.diff(t)>.10)+1):
            det[q]-=scan.median_filter(y[q],size=min(37,(len(q)//2)*2+1),mode='reflect')
        sig=scan.robust(det)
        assert abs(sig*1e6-float(row['noise_ppm']))<1e-4
        b=scan.predict(t,det,np.ones(len(t)),sig)
        off=b['epoch_btjd']-true;pn=b['period']
        out.append(dict(tic=tic,tmag=row['tmag'],depth_pct=d*100,nominal_secondary_ppt=d*11/.078,
                     limit_ppt=round(15000*sig,3),primary_offset_min=round(float(row['phase_error_min']),3),secondary_offset_min=round(secondary,3),
                     unclipped_p_d=pn,unclipped_primary_offset_min=round(abs((off+pn/2)%pn-pn/2)*1440,3)))
    write(R/'epoch_diagnostic.csv',out)
if __name__=='__main__':main()

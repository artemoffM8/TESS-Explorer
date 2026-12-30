"""Separate exact, rounded and conditional predictions for the seven primary epochs."""
from check import *
def main():
 d,t,y,X,g,err=group(0);R=resid(X)
 reported=np.array([-72,-107,112,246,-57,-78,-43],float)
 observed=np.array([-72,-120,124,258,-62,-62,-65],float)
 assert np.array_equal(np.round(R@y),observed)
 p=378.29;e=.15979;w=np.deg2rad(34.52)
 printed=20.82*86400*p*np.sqrt(1-e*e)/(2*pi*299792.458)*basis(2*pi*(t-832.52)/p,e,w)
 fit=least_squares(lambda x:R@(y-A*z(t,-x[0])),[0.])
 compare=dict(communicated=reported,rounded_elements=R@printed,exact_transfer=R@(A*z(t)),epoch_fitted=R@(A*z(t,-fit.x[0])),amplitude_fitted=R@(((R@z(t))@(R@y)/((R@z(t))@(R@z(t))))*z(t)))
 records=[dict(sector=d[i]['sector'],measured_s=(R@y)[i],rounded_observation=observed[i],**{f'{k}_s':c[i]for k,c in compare.items()})for i in range(len(t))]
 save('reconstruction',records)
 vals=[dict(calculation=k,rms_s=rms(c-(observed if k=='communicated' else R@y))) for k,c in compare.items()]
 save('reconstruction_rms',vals)
 assert abs(vals[2]['rms_s']-14.41125876357)<1.e-6
 assert abs(vals[3]['rms_s']-13.21191)<.0001
 for x in vals:print(x)
if __name__=='__main__':main()

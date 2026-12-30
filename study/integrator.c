/* Point-mass four-body model in inertial Cartesian coordinates.
   Fixed-step eighth order Runge-Kutta with coefficients provided at run time by scipy.
   Positions 0..11 in AU, velocities 12..23 in AU/day. No forces apart from Newtonian gravity. */
#include <math.h>
#include <string.h>
#define N 24
static void accel(double *y,double *mu,double *f){
    for(int k=0;k<12;k++){f[k]=y[12+k];f[12+k]=0;}
    for(int i=0;i<4;i++)for(int j=0;j<i;j++){
        double d[3],r2=0;
        for(int k=0;k<3;k++){d[k]=y[3*j+k]-y[3*i+k];r2+=d[k]*d[k];}
        double r3=1./(sqrt(r2)*r2);
        for(int k=0;k<3;k++){
            f[12+3*i+k]+=mu[j]*d[k]*r3;
            f[12+3*j+k]-=mu[i]*d[k]*r3;
        }
    }
}
static void step(double *y,double *mu,double dt,double *coef,double *out){
    double stage[12][N],temp[N];accel(y,mu,stage[0]);
    for(int s=1;s<=12;s++){
        memcpy(temp,y,N*sizeof(double));
        for(int j=0;j<s;j++){
            double c=dt*coef[s*12+j];
            if(c==0.)continue;
            for(int k=0;k<N;k++)temp[k]+=c*stage[j][k];
        }
        if(s<12)accel(temp,mu,stage[s]);
    }
    memcpy(out,temp,N*sizeof(double));
}
static double phase(double *a){return (a[0]-a[3])*(a[12]-a[15])+(a[1]-a[4])*(a[13]-a[16]);}
static double energy(double *y,double *mu){
    double total=0.;
    for(int i=0;i<4;i++){
        for(int k=0;k<3;k++){double v=y[12+3*i+k];total+=.5*mu[i]*v*v;}
        for(int j=0;j<i;j++){
            double r2=0;
            for(int k=0;k<3;k++){double d=y[3*i+k]-y[3*j+k];r2+=d*d;}
            total-=mu[i]*mu[j]/sqrt(r2);
        }
    }
    return total;
}
double integrate(double *y0,double *mu,double dt,double *coef,int n,double *events){
    double y[N],z[N],q[N],E=energy(y0,mu),err=0.;
    memcpy(y,y0,N*sizeof(double));int j=0;
    for(int i=0;i<120*n&&j<n;i++){
        step(y,mu,dt,coef,z);
        double a=phase(y),b=phase(z);
        if(i>2&&a*dt<0.&&b*dt>=0.){
            double t1=0.,t2=dt;
            for(int k=0;k<5;k++){
                double t=t1-a*(t2-t1)/(b-a);
                step(y,mu,t,coef,q);
                double v=phase(q);
                t1=t2;t2=t;a=b;b=v;
                if(fabs(b)<1e-17||fabs(t2-t1)<1e-13)break;
            }
            double *row=events+5*j;
            row[0]=i*dt+t2;row[1]=hypot(q[0]-q[3],q[1]-q[4]);
            row[2]=(mu[0]*q[2]+mu[1]*q[5])/(mu[0]+mu[1]);row[3]=q[2]-q[5];
            row[4]=hypot(q[12]-q[15],q[13]-q[16]);
            err=fmax(err,fabs(energy(q,mu)/E-1));j++;
        }
        memcpy(y,z,N*sizeof(double));
    }
    return j==n?err:-1.;
}

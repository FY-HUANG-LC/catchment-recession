#ifndef RECESSION_CONSTITUTIVE_H
#define RECESSION_CONSTITUTIVE_H
#include <cmath>
#include <stdexcept>
// All arguments dimensional SI. w is volumetric storage relative to psi=0.
namespace recession {
enum Mode { linearGardner, Gardner, VG };
struct Law {
    Mode mode; long double ss,sy,kappa,alpha,dtheta;
    Law(Mode m, double s, double y, double k, double a, double hu)
    :mode(m),ss(s),sy(y),kappa(k),alpha(a) {
        const long double b=alpha*hu;
        const long double v=std::sqrt(1+b*b);
        const long double deficit=b*b/(v*(v+1));
        dtheta=sy*(-std::expm1(-kappa*hu))/deficit;
    }
    long double W(long double p) const {
        if(p>=0) return ss*p;
        if(mode!=VG) return sy*std::expm1(kappa*p);
        const long double x=alpha*p, v=std::sqrt(1+x*x);
        return -dtheta*x*x/(v*(v+1));
    }
    // Integral W(p) dp, with zero at p=0. Use a series near zero
    // (threshold from cancellation in expm1(x)-x / asinh(x)-x).
    long double P(long double p) const {
        if(p>=0) return ss*p*p/2;
        if(mode!=VG){
            const long double x=kappa*p;
            const long double e=std::abs(x)<1e-3L ? x*x*(0.5L+x*(1.L/6+x*(1.L/24+x*(1.L/120+x*(1.L/720+x/5040))))) : std::expm1(x)-x;
            return sy/kappa*e;
        }
        const long double x=alpha*p;
        const long double a=std::abs(x)<1e-3L ? x*x*x*(-1.L/6+x*x*(3.L/40+x*x*(-5.L/112+x*x*35.L/1152))) : std::asinh(x)-x;
        return dtheta/alpha*a;
    }
    long double kr(long double p) const {
        if(p>=0) return 1;
        if(mode!=VG) return std::exp(kappa*p);
        const long double x=alpha*p, v=std::sqrt(1+x*x), se=1/v;
        const long double b=se*se/(1+std::abs(x)/v);
        return std::sqrt(se)*b*b;
    }
    long double KP(long double p) const {return p>=0?p:std::expm1(kappa*p)/kappa;}
    long double integralK(long double a,long double b) const {
        if(mode!=VG) return KP(b)-KP(a);
        if(a>=0) return b-a;
        // Split at the pressure-zero kink; 16-point Gauss-Legendre on unsaturated segment.
        const long double x[]={.095012509837637440185L,.28160355077925891323L,.45801677765722738634L,.61787624440264374845L,.75540440835500303390L,.86563120238783174388L,.94457502307323257608L,.98940093499164993260L};
        const long double w[]={.18945061045506849629L,.18260341504492358887L,.16915651939500253819L,.14959598881657673208L,.12462897125553387205L,.09515851168249278481L,.06225352393864789286L,.02715245941175409485L};
        const long double u=b<0?b:0, mid=(a+u)/2, half=(u-a)/2;
        long double sum=0; for(int i=0;i<8;++i) sum+=w[i]*(kr(mid-half*x[i])+kr(mid+half*x[i]));
        return half*sum+(b>0?b:0);
    }
    double capacity(double h,double lo,double hi) const {
        long double H=mode==linearGardner?0:h;
        return double((W(H-lo)-W(H-hi))/(hi-lo));
    }
    double storage(double h,double lo,double hi) const {
        if(mode==linearGardner) return capacity(0,lo,hi)*h;
        long double H=h;
        return double(((P(H-lo)-P(-lo))-(P(H-hi)-P(-hi)))/(hi-lo));
    }
    double conductivity(double h,double lo,double hi) const {
        long double H=mode==linearGardner?0:h;
        return double(integralK(H-hi,H-lo)/(hi-lo));
    }
};
}
#endif

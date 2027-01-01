// Orbit integration for the linear odd quadrupole. Each row maps three
// metric fields to shear U and current L_z. No time derivative is taken.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace {
using std::sqrt;
using std::min;
using std::max;
using std::vector;
using Field = std::array<double,3>;
using Kernel = std::array<double,6>;

struct Background {
    double r,x,rp,n;
};
struct Orbit {
    double z,v,angle;
    Orbit operator+(Orbit y) const {return {z+y.z,v+y.v,angle+y.angle};}
    Orbit operator*(double c) const {return {z*c,v*c,angle*c};}
};
struct Entry {
    int col;
    Kernel k;
};
struct Matrix {
    vector<int> starts{0};
    vector<Entry> entries;
};

struct Grid {
    int nt,nu,order,steps;
    double delay,zlow,inv_step;
    const double *times,*table;
    Background metric(double z) const {
        double pos=(z-zlow)*inv_step;
        int i=int(pos);
        double a=pos-i;
        const double *p=table+4*i;
        const double l=-a*(a-1)*(a-2)/6, m=(a+1)*(a-1)*(a-2)/2,
                     n=-(a+1)*a*(a-2)/2, o=(a+1)*a*(a-1)/6;
        auto val=[&](int j){return l*p[j-4]+m*p[j]+n*p[j+4]+o*p[j+8];};
        return {val(0),val(1),val(2),val(3)};
    }
    // Free R travels outward, free S inward and free Z vertically.
    // Evaluate their nonsmooth cutoffs before interpolating the residual.
    Field initial(double t,double d) const {
        double e=max(0.,d-2*t), f=max(0.,d-t);
        auto pulse=[&](double s){
            auto a=metric(-s);
            return (a.rp*s-1.5*a.r)*(s/delay)*(s/delay);
        };
        double r=metric(-f).r;
        return {pulse(d),pulse(e),-2*r*r*f*(f/delay)*(f/delay)};
    }
    int stencil(double t,double d,double *wt,double *wd) const {
        int i=std::upper_bound(times,times+nt,t)-times-order/2;
        i=max(0,min(nt-order,i));
        double a=d*nu/delay;
        int j=max(0,min(nu+1-order,int(a)+1-order/2));
        for(int b=0;b<order;++b){
            double x=1,y=1;
            for(int c=0;c<order;++c)if(b!=c){
                x*=(t-times[i+c])/(times[i+b]-times[i+c]);
                y*=(a-j-c)/(b-c);
            }
            wt[b]=x; wd[b]=y;
        }
        return i*(nu+1)+j;
    }
};

// Backward proper-particle trajectory, parametrized by positive coordinate lag.
struct Path {
    const Grid& grid;
    double q,J,rootJ,span,h;
    Orbit p[17],k[17];
    Orbit rhs(Orbit a) const {
        auto m=grid.metric(a.z);
        double angular=m.x/(m.r*m.r);
        return {-a.v,(m.n*m.x-(m.rp/m.r-m.n)*angular*J)/q,
                rootJ*angular/sqrt(q)};
    }
    Path(const Grid &g,double energy2,double j,double z,double v,double end):
        grid(g),q(energy2),J(j),rootJ(sqrt(J)),span(end),h(end/g.steps){
        p[0]={z,v,0};
        for(int i=0;i<grid.steps;++i){
            Orbit x=p[i], a=k[i]=rhs(x), b=rhs(x+a*(h/2)),
                  c=rhs(x+b*(h/2)), e=rhs(x+c*h);
            p[i+1]=x+(a+(b+c)*2+e)*(h/6);
        }
        k[grid.steps]=rhs(p[grid.steps]);
    }
    Orbit at(double lag) const {
        int i=min(grid.steps-1,int(lag/h));
        double x=lag/h-i, y=1-x;
        return p[i]*(y*y*(1+2*x))+p[i+1]*(x*x*(1+2*y))+
               (k[i]*y+k[i+1]*(-x))*(h*x*y);
    }
    // Solve d=0 (sign +1) or d-2t=0 (sign -1).
    double crossing(double t,int sign,double cap) const {
        double s=max(0.,min(cap,(sign*t-p[0].z)/(sign-p[0].v)));
        for(int l=0;l<5;++l){
            auto a=at(s);
            double e=sign*(t-s)-a.z;
            if(std::abs(e)<2e-15) break;
            s=max(0.,min(cap,s+e/(sign-a.v)));
        }
        return s;
    }
};

double poly(const double *c,int n,double z,double &der){
    double p=c[n-1];der=0;
    for(int j=n-2;j>=0;--j){der=der*z+p;p=p*z+c[j];}
    return p;
}
}

// kind=0 for reference, 1 for signed distribution difference divided by 1e-9.
// The driver supplies Gauss nodes and Jacobi weights, as pairs of doubles.
extern "C" void* build_kernel(int kind, int nt,int nu,int order,int steps,
        double delay,double zlow,double inv_step,const double *times,const double *table,
        int ne,int nm,int nl,const double *energies,const double *angles,const double *lags,
        const double *coeff,int length,double *free_part){
    Grid grid{nt,nu,order,steps,delay,zlow,inv_step,times,table};
    auto result=new Matrix;
    vector<Kernel> row(nt*(nu+1));
    const double pi=std::acos(-1.), Q=kind?1.2:2., exponent=kind?2.5:.5;
    for(int it=0;it<nt;++it)for(int iu=0;iu<=nu;++iu){
        double t=times[it],d=delay*iu/nu,z=t-d;
        auto m=grid.metric(z);
        double *out=free_part+2*(it*(nu+1)+iu);
        out[0]=out[1]=0;
        if(t>0 && iu>0 && m.x<Q){
            const double range=Q-m.x,y=m.r*m.r,N=sqrt(m.x);
            const double measure=pi*std::pow(range,exponent+1.5)/(m.x*N);
            const double maxlag=min(t,d/(1-sqrt(1-1/Q)));
            int lo=int(row.size()),hi=-1;
            for(int ie=0;ie<ne;++ie){
                const double e=energies[2*ie], q=m.x+range*e, E=sqrt(q), W=E/N;
                const double P2=e*range/m.x, speed=sqrt(P2)/W, gap=range*(1-e);
                double fe[3]={},fj[3]={};
                if(kind){
                    for(int l=0;l<=2;++l){
                        double a;
                        double b=poly(coeff+l*length,length,gap,a);
                        double factor=(l==0?gap*gap:l==1?gap:1.);
                        fe[l]=factor*((gap-2*q*(5.5-l))*b-2*q*gap*a);
                        fj[l]=factor*gap*E*l*b;
                    }
                }else fe[0]=(gap-3*q)*coeff[0];
                for(int im=0;im<nm;++im){
                    const double mu=angles[2*im],v=speed*mu,J=y*P2*(1-mu*mu),j=sqrt(J);
                    const double fE=fe[0]+J*(fe[1]+J*fe[2]), fJ=fj[1]+J*fj[2];
                    const double dp=measure*energies[2*ie+1]*angles[2*im+1];
                    const double U=dp*J*J/(4*W), L=dp*N*v*J/2;
                    Path orbit(grid,q,J,z,v,maxlag);
                    double end=maxlag;
                    if(t-end-orbit.at(end).z<0)end=orbit.crossing(t,1,end);
                    // Split at the incoming front where the analytic S pulse turns on.
                    double split=end;
                    if(z+t>0 && orbit.at(end).z+t-end<0)split=orbit.crossing(t,-1,end);
                    for(int part=0;part<2;++part){
                        double start=part?split:0,width=part?end-split:split;
                        if(width<=0)continue;
                        for(int l=0;l<nl;++l){
                            double s=start+width*lags[2*l],wt=width*lags[2*l+1];
                            auto p=orbit.at(s);
                            double t0=t-s, d0=max(0.,min(d,t0-p.z));
                            auto b=grid.metric(p.z);
                            double h=b.x/(E*b.r*b.r);
                            double R=-(h*fE+2*fJ*(1-p.v))/(2*b.r);
                            double S=-(h*fE+2*fJ*(1+p.v))/(2*b.r);
                            double Z=p.v*fE*b.x/(b.r*b.r*b.r*b.r);
                            double c=std::cos(p.angle)*wt, a=std::sin(p.angle)*wt;
                            Kernel K{U*c*R,U*c*S,-U*a*Z/j,L*j*a*R,L*j*a*S,L*c*Z};
                            auto I=grid.initial(t0,d0);
                            for(int k=0;k<3;++k){
                                out[0]+=K[k]*I[k];
                                out[1]+=K[k+3]*I[k];
                            }
                            double A[8],B[8];
                            int idx=grid.stencil(t0,d0,A,B);
                            lo=min(lo,idx);
                            hi=max(hi,idx+(order-1)*(nu+2));
                            for(int i=0;i<order;++i){
                                Kernel *dest=&row[idx+i*(nu+1)];
                                for(int b=0;b<order;++b){
                                    double f=A[i]*B[b];
                                    for(int k=0;k<6;++k)dest[b][k]+=f*K[k];
                                }
                            }
                        }
                    }
                }
            }
            for(int i=lo;i<=hi;++i){
                if(row[i]!=Kernel{})result->entries.push_back({i,row[i]});
                row[i]={};
            }
        }
        result->starts.push_back(int(result->entries.size()));
    }
    return result;
}

extern "C" void apply_kernel(const Matrix *m,const double *fields,double *out){
    for(size_t i=0;i+1<m->starts.size();++i){
        double U=0,L=0;
        for(int j=m->starts[i];j<m->starts[i+1];++j){
            const auto &a=m->entries[j];
            auto v=fields+3*a.col;
            for(int k=0;k<3;++k){U+=a.k[k]*v[k];L+=a.k[k+3]*v[k];}
        }
        out[2*i]=U;out[2*i+1]=L;
    }
}
extern "C" void release_kernel(Matrix *m){delete m;}

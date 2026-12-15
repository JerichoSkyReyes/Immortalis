// Optional CPU kernels. No fast-math, no global state, no I/O.
// Public entry points accept C-contiguous component-major float64 buffers.
// The Python wrapper checks shapes, positivity, finiteness and CFL.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

#ifdef _WIN32
#define IMM_API extern "C" __declspec(dllexport)
#else
#define IMM_API extern "C"
#endif
using I = std::int64_t;
constexpr double gm = 5.0/3.0;

static inline double limited(double x,double y,int mc) {
    if ((x<=0 && y>=0)||(x>=0 && y<=0)) return 0;
    double m=std::min(std::abs(x),std::abs(y));
    if(mc) m=std::min(2*m, .5*std::abs(x+y));
    return std::copysign(m,x);
}

static inline double flux(const double w[5],int ax,double q[5],double f[5]) {
    const double d=w[0], p=w[4], a=w[ax+1];
    q[0]=d;
    double v2=0;
    for(int c=1;c<=3;c++) {
        q[c]=d*w[c];
        v2+=w[c]*w[c];
    }
    q[4]=p/(gm-1)+.5*d*v2;
    for(int c=0;c<5;c++) f[c]=a*q[c];
    f[ax+1]+=p;
    f[4]+=a*p;
    return std::abs(a)+std::sqrt(gm*p/d);
}

// Inputs w=(rho,ux,uy,uz,P). A face is evaluated exactly once and its
// numerical flux is used with opposite signs for its adjacent cells.
IMM_API double imm_rhs(const double* w,double* out,double* face,int nx,int ny,int nz,
                       double dx,int mc,int threads) {
    I shape[]={nx,ny,nz},stride[]={I(ny)*nz,nz,1};
    I N=I(nx)*ny*nz;
    double sum=0;
    for(int ax=0;ax<3;ax++) {
        const I n=shape[ax], s=stride[ax];
        if(n==1) continue;
        double top=0;
        int bad=0;
        #pragma omp parallel for num_threads(threads) schedule(static) reduction(max:top,bad)
        for(I i=0;i<N;i++) {
            I a=(i/s)%n;
            I prev=i+(a==0 ? n-1:-1)*s;
            I next=i+(a==n-1 ? 1-n:1)*s;
            I after=i+(a>=n-2 ? 2-n:2)*s;
            double L[5],R[5];
            for(int c=0;c<5;c++) {
                const double* t=w+c*N;
                double d=t[next]-t[i];
                L[c]=t[i]+.5*limited(t[i]-t[prev],d,mc);
                R[c]=t[next]-.5*limited(d,t[after]-t[next],mc);
            }
            if(!(L[0]>0 && R[0]>0 && L[4]>0 && R[4]>0)) {
                bad=1;
                continue;
            }
            double ql[5],qr[5],fl[5],fr[5];
            double speed=std::max(flux(L,ax,ql,fl),flux(R,ax,qr,fr));
            top=std::max(top,speed);
            for(int c=0;c<5;c++) face[i+c*N]=.5*(fl[c]+fr[c]-speed*(qr[c]-ql[c]));
        }
        if(bad) return -1;
        sum+=top;
        #pragma omp parallel for num_threads(threads) schedule(static)
        for(I j=0;j<5*N;j++) {
            I prev=j+((j/s)%n==0 ? n-1:-1)*s;
            out[j]+=(face[prev]-face[j])/dx;
        }
    }
    return sum;
}

struct Cloud {
    I lo[3],hi[3];
    double f[3];
    Cloud(const double* x,I i,I count,int n,double scale) {
        for(int d=0;d<3;d++) {
            double t=scale*x[i+count*d];
            I p=I(t);
            f[d]=t-p;
            lo[d]=p%n;
            hi[d]=(lo[d]+1)%n;
        }
    }
    inline I address(int b,int n,double &wt) const {
        I ind=0;
        wt=1.;
        for(int d=0;d<3;d++) {
            const bool upper=b&(4>>d);
            ind=ind*n+(upper?hi[d]:lo[d]);
            wt*=upper?f[d]:1.-f[d];
        }
        return ind;
    }
};

// Serial scatter has deterministic summation order for any thread count.
IMM_API void imm_count(const double* x,double* rho,I count,int n,double scale) {
    for(I i=0;i<count;i++) {
        Cloud c(x,i,count,n,scale);
        for(int b=0;b<8;b++) {
            double w;
            I cell=c.address(b,n,w);
            rho[cell]+=w;
        }
    }
}

IMM_API void imm_gather(const double* x,const double* field,double* result,
                        I count,int n,double scale,int threads) {
    const I N=I(n)*n*n;
    #pragma omp parallel for num_threads(threads) schedule(static)
    for(I i=0;i<count;i++) {
        Cloud c(x,i,count,n,scale);
        double sums[3]={};
        for(int b=0;b<8;b++) {
            double w;
            I cell=c.address(b,n,w);
            for(int j=0;j<3;j++) sums[j]+=w*field[cell+j*N];
        }
        for(int j=0;j<3;j++) result[i+j*count]=sums[j];
    }
}

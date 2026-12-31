// Groups of particles in a periodic box, for validation/halos.py.
//
// groups   friends of friends: particles closer than a linking length belong together
// spheres  around given centres, the radius inside which the mean density still
//          exceeds a threshold, and the particles in it
// deposit  what the particles carry, shared among the eight nearest nodes of a mesh
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <vector>
#include <omp.h>

#if defined(_WIN32)
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif

using I=std::int64_t;

namespace {
struct Cells {
    int n;
    double scale;
    std::vector<I> start,item;
    std::vector<float> pos;            // sorted by cell, for the cache

    Cells(const float* x,I count,double length,int n):n(n),scale(n/length),start(I(n)*n*n+1),item(count),pos(3*count) {
        std::vector<I> cell(count);
        for(I i=0;i<count;i++) {
            cell[i]=address(x[i],x[i+count],x[i+2*count]);
            start[cell[i]+1]++;
        }
        std::partial_sum(start.begin(),start.end(),start.begin());
        std::vector<I> next(start.begin(),start.end()-1);
        for(I i=0;i<count;i++) {
            I j=next[cell[i]]++;
            item[j]=i;
            for(int d=0;d<3;d++) pos[3*j+d]=x[i+d*count];
        }
    }
    int along(double v) const {
        int c=int(std::floor(v*scale))%n;
        return c<0?c+n:c;
    }
    I address(double x,double y,double z) const { return (I(along(x))*n+along(y))*n+along(z); }
};

inline float wrap(float d,float length) {
    if(d>.5f*length) return d-length;
    if(d<-.5f*length) return d+length;
    return d;
}

I root(std::vector<I>& up,I i) {
    while(up[i]!=i) {
        up[i]=up[up[i]];
        i=up[i];
    }
    return i;
}
}

API void use_threads(int threads) { omp_set_num_threads(threads); }

// x is (3, count) in [0, length). label gets the lowest index of the members of its group.
//
// The particles are sorted into cells, `each` along a side for each particle along a side but
// no smaller than the linking length, and inside them into blocks so small that all particles of a block are friends. Only blocks are joined, by
// the first pair that is close enough, so dense places cost little.
API int groups(const float* x,I count,double length,double link,double each,I* label) {
    const int n=int(std::min(length/link,std::max(4.,each*std::cbrt(double(count)))));
    if(n<4 || count<1) return 1;
    const int fine=int(std::sqrt(3.)*length/n/link)+1;
    const double size=length/n/fine;
    Cells c(x,count,length,n);
    std::vector<I> where(I(n)*n*n+1),from;             // first block of a cell, first particle of a block
    std::vector<short> at;                             // place of a block inside its cell
    from.reserve(count+1);
    at.reserve(3*count);
    {
        std::vector<std::pair<int,I>> order;
        std::vector<I> item;
        std::vector<float> pos;
        for(I cell=0;cell<I(n)*n*n;cell++) {
            where[cell]=I(from.size());
            const I s=c.start[cell],m=c.start[cell+1]-s;
            if(!m) continue;
            const int corner[3]={int(cell/n/n),int(cell/n%n),int(cell%n)};
            order.clear();
            for(I p=s;p<s+m;p++) {
                int key=0;
                for(int d=0;d<3;d++)
                    key=key*fine+std::min(fine-1,std::max(0,int((c.pos[3*p+d]-corner[d]*(length/n))/size)));
                order.push_back({key,p});
            }
            if(m>1) {
                std::sort(order.begin(),order.end());
                item.assign(c.item.begin()+s,c.item.begin()+s+m);
                pos.assign(c.pos.begin()+3*s,c.pos.begin()+3*(s+m));
                for(I i=0;i<m;i++) {
                    c.item[s+i]=item[order[i].second-s];
                    for(int d=0;d<3;d++) c.pos[3*(s+i)+d]=pos[3*(order[i].second-s)+d];
                }
            }
            for(I i=0;i<m;i++) if(i==0 || order[i].first!=order[i-1].first) {
                from.push_back(s+i);
                at.push_back(short(order[i].first/fine/fine));
                at.push_back(short(order[i].first/fine%fine));
                at.push_back(short(order[i].first%fine));
            }
        }
    }
    const I blocks=I(from.size());
    where.back()=blocks;
    from.push_back(count);
    std::vector<I> up(blocks);
    std::iota(up.begin(),up.end(),I(0));
    const float L=float(length),b2=float(link*link);
    const int reach=int(link/size)+1;                  // blocks further apart have no friends
    int side[14][3],m=0;
    for(int i=-1;i<2;i++) for(int j=-1;j<2;j++) for(int k=-1;k<2;k++)
        if(i>0 || (i==0 && (j>0 || (j==0 && k>=0)))) { side[m][0]=i; side[m][1]=j; side[m++][2]=k; }
    auto friends=[&](I a,I b) {
        for(I p=from[a];p<from[a+1];p++) for(I q=from[b];q<from[b+1];q++) {
            float r2=0;
            for(int d=0;d<3;d++) {
                const float t=wrap(c.pos[3*p+d]-c.pos[3*q+d],L);
                r2+=t*t;
            }
            if(r2<=b2) return true;
        }
        return false;
    };
    auto join=[&](int i,int j,int k,const int* s) {
        const I here=(I(i)*n+j)*n+k,there=(I((i+s[0])%n)*n+(j+s[1]+n)%n)*n+(k+s[2]+n)%n;
        if(where[there]==where[there+1]) return;
        for(I a=where[here];a<where[here+1];a++) {
            I ra=root(up,a);
            for(I b=there==here?a+1:where[there];b<where[there+1];b++) {
                if(up[b]==ra) continue;
                bool near=true;
                for(int d=0;d<3;d++) near=near && std::abs(at[3*b+d]+s[d]*fine-at[3*a+d])<=reach;
                if(!near) continue;
                I rb=root(up,b);
                if(rb==ra || !friends(a,b)) continue;
                if(rb<ra) std::swap(ra,rb);
                up[rb]=ra;
            }
        }
    };
    // slabs of cells, whose blocks lie side by side in memory, go to different threads;
    // the faces between the slabs follow one by one
    const int slabs=std::min(omp_get_max_threads(),n);
    auto first=[&](int t) { return int(I(n)*t/slabs); };
    #pragma omp parallel for schedule(static,1)
    for(int t=0;t<slabs;t++)
        for(int i=first(t);i<first(t+1);i++) for(int j=0;j<n;j++) for(int k=0;k<n;k++)
            for(auto& s:side) if(s[0]==0 || i+1<first(t+1)) join(i,j,k,s);
    for(int t=0;t<slabs;t++)
        for(int j=0;j<n;j++) for(int k=0;k<n;k++)
            for(auto& s:side) if(s[0]) join(first(t+1)-1,j,k,s);
    std::vector<I> lowest(blocks,count);
    for(I a=0;a<blocks;a++) {
        I r=root(up,a);
        for(I p=from[a];p<from[a+1];p++) lowest[r]=std::min(lowest[r],c.item[p]);
    }
    for(I a=0;a<blocks;a++) {
        const I r=lowest[root(up,a)];
        for(I p=from[a];p<from[a+1];p++) label[c.item[p]]=r;
    }
    return 0;
}

// For each centre (3, many): out holds the radius of `over` times the mean density of the
// box and the particles inside, up to a radius of `reach`.
API int spheres(const float* x,I count,double length,int n,const double* centre,I many,double over,double reach,double* out) {
    if(n<4 || count<1 || reach>=.5*length) return 1;
    Cells c(x,count,length,n);
    const double mean=count/(length*length*length)*over*4.18879020478639;
    #pragma omp parallel for schedule(dynamic,16)
    for(I h=0;h<many;h++) {
        std::vector<double> r2;
        double at[3]={centre[h],centre[h+many],centre[h+2*many]};
        for(double far=std::min(reach,2*length/n);;far=std::min(reach,2*far)) {
            r2.clear();
            const int w=std::min(int(far*c.scale)+1,n/2);
            const int o[3]={c.along(at[0]),c.along(at[1]),c.along(at[2])};
            const int hi=2*w+1>n?w-1:w;
            for(int i=-w;i<=hi;i++) for(int j=-w;j<=hi;j++) for(int k=-w;k<=hi;k++) {
                const I cell=(I((o[0]+i+n)%n)*n+(o[1]+j+n)%n)*n+(o[2]+k+n)%n;
                for(I p=c.start[cell];p<c.start[cell+1];p++) {
                    double s=0;
                    for(int d=0;d<3;d++) {
                        double t=std::fabs(c.pos[3*p+d]-at[d]);
                        t=std::min(t,length-t);
                        s+=t*t;
                    }
                    if(s<far*far) r2.push_back(s);
                }
            }
            const double inside=double(r2.size());
            if(inside<mean*far*far*far || far>=reach) break;       // the edge lies inside
        }
        std::sort(r2.begin(),r2.end());
        // outwards from the 20th particle to the first place where the mean density is too low
        I in=0;
        for(I i=0;i<I(r2.size());i++) {
            const double r=std::sqrt(r2[i]);
            if(i+1>=mean*r*r*r) in=i+1;
            else if(i>=20) break;
        }
        out[h]=std::cbrt(in/mean);
        out[h+many]=double(in);
    }
    return 0;
}

// x is (3, count), what is (kinds, count), out is (kinds, n, n, n) and gets the sums.
API void deposit(const double* x,const double* what,I count,int kinds,double length,int n,double* out) {
    const double scale=n/length;
    const I N=I(n)*n*n;
    for(I i=0;i<count;i++) {
        int low[3],high[3];
        double f[3];
        for(int d=0;d<3;d++) {
            double t=x[i+d*count]*scale,b=std::floor(t);
            f[d]=t-b;
            low[d]=((int(b)%n)+n)%n;
            high[d]=low[d]+1==n?0:low[d]+1;
        }
        for(int b=0;b<8;b++) {
            const I cell=(I(b&1?high[0]:low[0])*n+(b&2?high[1]:low[1]))*n+(b&4?high[2]:low[2]);
            const double w=(b&1?f[0]:1-f[0])*(b&2?f[1]:1-f[1])*(b&4?f[2]:1-f[2]);
            for(int k=0;k<kinds;k++) out[cell+k*N]+=w*what[i+k*count];
        }
    }
}

// Gravity between particles of different mass in a periodic box, for validation/tree.py.
//
// The pull of a mass point is split in two. The far part is smooth and comes from a mesh,
// which Python transforms; `deposit` and `gather` connect the particles with it. The near
// part fades beyond a few cells of that mesh and is summed here: over single particles, and
// over cells of a tree with their mass and second moments where those are far enough away
// for their size. Particles that lie close together share one walk through the tree.
//
// cycle moves the particles through one step of the mesh. Each one takes the longest of the
// steps 1, 1/2, 1/4 ... of it that its acceleration allows: kick, drift, kick.
//
// Lengths are comoving. x' = u / a^2 and u' = g / a in units of the Hubble time, and masses
// are such that a point pulls with m / r^2.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <numeric>
#include <parallel/algorithm>
#include <vector>
#include <omp.h>

#if defined(_WIN32)
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif

using I=std::int64_t;

namespace {
constexpr int LEAF=8,GROUP=48,DEEPEST=14,BITS=21;

struct Node {
    double c[3];                       // centre of mass
    float q[6];                        // second moments around it: xx yy zz xy xz yz
    float m,far,h;                     // mass; distance from c within which all lie; widest softening
    int first,count,next,leaf;         // its particles; the node behind its last descendant
};

struct Lists {                         // what pulls on a group, seen from its middle
    std::vector<float> x,y,z,m,h;      // particles
    std::vector<float> cx,cy,cz,cm,q[6];
    void clear() {
        for(auto* v:{&x,&y,&z,&m,&h,&cx,&cy,&cz,&cm}) v->clear();
        for(auto& v:q) v.clear();
    }
};

struct World {
    I n;
    double L,om,cut;
    float alpha;                       // 1 / (2 split)
    float open,widest;                 // allowed share of the error of a cell; largest far / distance
    double eta;
    bool fresh=true;                   // no accelerations yet
    std::vector<double> x;             // (n, 3)
    std::vector<float> u,near,far;     // (n, 3): a^2 dx/dt, near and far part of the force
    std::vector<unsigned char> kind,rung;
    std::vector<int> id;
    std::vector<float> mass,soft;      // of each kind. soft: radius beyond which the force is that of a point
    std::vector<Node> node;
    std::vector<std::pair<int,int>> branch;   // nodes [from, to) that one thread handles
    std::vector<int> stem;                    // nodes above the branches
    std::vector<std::pair<int,int>> group;    // particles [from, to) that share a walk
    I built=0,kicked=0,pairs=0,cells=0,forces=0,substeps=0,since=0;
};

// -- the tree -----------------------------------------------------------------------------------
inline std::uint64_t spread(std::uint64_t v) {
    v&=0x1fffff;
    v=(v|v<<32)&0x1f00000000ffffULL;
    v=(v|v<<16)&0x1f0000ff0000ffULL;
    v=(v|v<<8)&0x100f00f00f00f00fULL;
    v=(v|v<<4)&0x10c30c30c30c30c3ULL;
    return (v|v<<2)&0x1249249249249249ULL;
}

using Key=std::pair<std::uint64_t,int>;

template<class T> void order(std::vector<T>& v,const std::vector<Key>& key,int each) {
    std::vector<T> old(v.size());
    old.swap(v);
    #pragma omp parallel for schedule(static)
    for(I i=0;i<I(key.size());i++) for(int d=0;d<each;d++) v[i*each+d]=old[I(key[i].second)*each+d];
}

void grow(const std::vector<Key>& key,int lo,int hi,int shift,int stop,std::vector<Node>& out,std::vector<int>* open) {
    // nodes in the order of a walk; with `open` those with at most `stop` particles are left for later
    const std::size_t me=out.size();
    out.push_back({});
    out[me].first=lo;
    out[me].count=hi-lo;
    if(open && hi-lo<=stop) {
        open->push_back(int(me));
        open->push_back(shift);
        out[me].next=int(me)+1;
        return;
    }
    int at[9];
    bool split=false;
    while(hi-lo>LEAF && shift>=0 && !split) {
        at[0]=lo;
        for(int o=0;o<8;o++)
            at[o+1]=int(std::partition_point(key.begin()+at[o],key.begin()+hi,[&](const Key& k) { return int(k.first>>shift&7)<=o; })-key.begin());
        for(int o=0;o<8;o++) split=split || (at[o+1]>at[o] && at[o+1]-at[o]<hi-lo);
        shift-=3;
    }
    if(split) {
        for(int o=0;o<8;o++) if(at[o+1]>at[o]) grow(key,at[o],at[o+1],shift,stop,out,open);
    } else out[me].leaf=1;
    out[me].next=int(out.size());
}

void moments(World& w,int k) {
    Node& a=w.node[k];
    double m=0,c[3]={0,0,0};
    float h=0;
    const double* o=&w.x[3*I(a.first)];
    if(a.leaf) {
        for(I i=a.first;i<I(a.first)+a.count;i++) {
            const double p=w.mass[w.kind[i]];
            m+=p;
            h=std::max(h,w.soft[w.kind[i]]);
            for(int d=0;d<3;d++) c[d]+=p*(w.x[3*i+d]-o[d]);
        }
    } else for(int j=k+1;j<a.next;j=w.node[j].next) {
        const Node& b=w.node[j];
        m+=b.m;
        h=std::max(h,b.h);
        for(int d=0;d<3;d++) c[d]+=b.m*(b.c[d]-o[d]);
    }
    for(int d=0;d<3;d++) a.c[d]=o[d]+c[d]/m;
    double q[6]={0,0,0,0,0,0},far=0;
    auto add=[&](const double* p,double mass) {
        const double x=p[0]-a.c[0],y=p[1]-a.c[1],z=p[2]-a.c[2];
        q[0]+=mass*x*x; q[1]+=mass*y*y; q[2]+=mass*z*z;
        q[3]+=mass*x*y; q[4]+=mass*x*z; q[5]+=mass*y*z;
        return x*x+y*y+z*z;
    };
    if(a.leaf) {
        for(I i=a.first;i<I(a.first)+a.count;i++) far=std::max(far,add(&w.x[3*i],w.mass[w.kind[i]]));
        far=std::sqrt(far);
    } else {
        for(int j=k+1;j<a.next;j=w.node[j].next) {
            const Node& b=w.node[j];
            far=std::max(far,std::sqrt(add(b.c,b.m))+b.far);
            for(int d=0;d<6;d++) q[d]+=b.q[d];
        }
        if(a.count<=1024) {                        // the bound above is 10-30% too wide
            double r=0;
            for(I i=a.first;i<I(a.first)+a.count;i++) {
                const double x=w.x[3*i]-a.c[0],y=w.x[3*i+1]-a.c[1],z=w.x[3*i+2]-a.c[2];
                r=std::max(r,x*x+y*y+z*z);
            }
            far=std::sqrt(r);
        }
    }
    a.m=float(m);
    a.h=h;
    a.far=float(far*1.000001);
    for(int d=0;d<6;d++) a.q[d]=float(q[d]);
}

void refit(World& w) {
    #pragma omp parallel for schedule(dynamic,4)
    for(int b=0;b<int(w.branch.size());b++)
        for(int k=w.branch[b].second-1;k>=w.branch[b].first;k--) moments(w,k);
    for(int j=int(w.stem.size())-1;j>=0;j--) moments(w,w.stem[j]);
}

void build(World& w) {
    const int n=int(w.n);
    std::vector<Key> key(n);
    const double L=w.L,scale=(1<<BITS)/L;
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;i++) {
        std::uint64_t k=0;
        for(int d=0;d<3;d++) {
            double& x=w.x[3*I(i)+d];
            x-=L*std::floor(x/L);
            if(x>=L) x=0;
            k|=spread(std::min(std::uint64_t(x*scale),std::uint64_t((1<<BITS)-1)))<<(2-d);
        }
        key[i]={k,i};
    }
    __gnu_parallel::sort(key.begin(),key.end());
    order(w.x,key,3); order(w.u,key,3); order(w.near,key,3); order(w.far,key,3);
    order(w.kind,key,1); order(w.rung,key,1); order(w.id,key,1);
    // the upper part first, then every branch by one thread, then all in the order of a walk
    std::vector<Node> top;
    std::vector<int> open;
    grow(key,0,n,3*BITS-3,std::max(LEAF,n/256),top,&open);
    const int many=int(open.size()/2);
    std::vector<std::vector<Node>> part(many);
    #pragma omp parallel for schedule(dynamic,1)
    for(int b=0;b<many;b++) {
        const Node& a=top[open[2*b]];
        grow(key,a.first,a.first+a.count,open[2*b+1],0,part[b],nullptr);
    }
    std::vector<int> place(top.size()+1);
    w.branch.assign(many,{});
    w.stem.clear();
    int at=0;
    for(int k=0,b=0;k<int(top.size());k++) {
        place[k]=at;
        if(b<many && open[2*b]==k) {
            w.branch[b]={at,at+int(part[b].size())};
            at+=int(part[b++].size());
        } else {
            w.stem.push_back(at);
            at++;
        }
    }
    place[top.size()]=at;
    w.node.resize(at);
    #pragma omp parallel for schedule(dynamic,1)
    for(int b=0;b<many;b++) {
        const int from=w.branch[b].first;
        for(std::size_t j=0;j<part[b].size();j++) {
            w.node[from+j]=part[b][j];
            w.node[from+j].next+=from;
        }
    }
    for(int k=0,b=0;k<int(top.size());k++) {
        if(b<many && open[2*b]==k) { b++; continue; }
        w.node[place[k]]=top[k];
        w.node[place[k]].next=place[top[k].next];
    }
    refit(w);
    w.group.clear();
    for(int k=0;k<at;) {
        const Node& a=w.node[k];
        if(a.count<=GROUP || a.leaf) {
            for(int f=a.first;f<a.first+a.count;f+=GROUP) w.group.push_back({f,std::min(f+GROUP,a.first+a.count)});
            k=a.next;
        } else k++;
    }
    w.built++;
    w.since=0;
}

// -- forces ----------------------------------------------------------------------------------------
inline float fade(float v) {                       // exp(-v) for v >= 0, to 2e-7
    const float t=-1.44269504f*v,n=std::floor(t),f=t-n;
    const float p=1.f+f*(.693147182f+f*(.240226462f+f*(.0555032721f+f*(.00967884021f+f*(.00124395173f+f*.000221401973f)))));
    const std::int32_t e=(std::int32_t(std::max(n,-126.f))+127)<<23;
    float s;
    std::memcpy(&s,&e,4);
    return p*s;
}

inline float fringe(float u,float e) {             // erfc(u) with e = exp(-u^2), Abramowitz & Stegun 7.1.26
    const float t=1.f/(1.f+.3275911f*u);
    return t*(.254829592f+t*(-.284496736f+t*(1.421413741f+t*(-1.453152027f+t*1.061405429f))))*e;
}

constexpr float ROOT=1.128379167f;                 // 2 / sqrt(pi)

// The force on a point from the lists, and with P what it needs to be taken to infinity.
template<bool P> void pull(const Lists& l,float x,float y,float z,float h,float alpha,float* g,double& phi) {
    float ax=0,ay=0,az=0,p=0;
    {
        const float *X=l.x.data(),*Y=l.y.data(),*Z=l.z.data(),*M=l.m.data(),*H=l.h.data();
        const int n=int(l.x.size());
        #pragma omp simd reduction(+:ax,ay,az,p)
        for(int j=0;j<n;j++) {
            const float dx=X[j]-x,dy=Y[j]-y,dz=Z[j]-z,r2=dx*dx+dy*dy+dz*dz+1e-30f;
            const float s=1.f/std::sqrt(r2),r=r2*s,u=alpha*r,e=fade(u*u),c=fringe(u,e);
            const float b=1.f/std::max(H[j],h),v=r*b;
            // inside its softening radius a particle is a Wendland C2 cloud
            const float soft=((21.f*v-90.f)*v+140.f)*v*v*v-84.f*v*v+14.f;
            const float f=M[j]*(c+ROOT*u*e)*(v<1.f?soft*b*b*b:s*s*s);
            ax+=f*dx; ay+=f*dy; az+=f*dz;
            if(P) {
                const float w=(((-3.f*v+15.f)*v-28.f)*v+21.f)*v*v*v*v-7.f*v*v+3.f;
                p+=r2>1e-20f?M[j]*(v<1.f?w*b-(1.f-c)*s:c*s):M[j]*(3.f*b-ROOT*alpha);
            }
        }
    }
    {
        const float *X=l.cx.data(),*Y=l.cy.data(),*Z=l.cz.data(),*M=l.cm.data();
        const float *xx=l.q[0].data(),*yy=l.q[1].data(),*zz=l.q[2].data(),*xy=l.q[3].data(),*xz=l.q[4].data(),*yz=l.q[5].data();
        const int n=int(l.cx.size());
        #pragma omp simd reduction(+:ax,ay,az,p)
        for(int j=0;j<n;j++) {
            const float dx=X[j]-x,dy=Y[j]-y,dz=Z[j]-z,r2=dx*dx+dy*dy+dz*dz;
            const float s=1.f/std::sqrt(r2),s2=s*s,u=alpha*r2*s,u2=u*u,e=fade(u2),c=fringe(u,e),t=ROOT*u*e;
            const float g0=c+t,g1=3.f*g0+2.f*t*u2,g2=5.f*g1+4.f*t*u2*u2;
            const float qx=xx[j]*dx+xy[j]*dy+xz[j]*dz,qy=xy[j]*dx+yy[j]*dy+yz[j]*dz,qz=xz[j]*dx+yz[j]*dy+zz[j]*dz;
            const float trace=xx[j]+yy[j]+zz[j],along=(qx*dx+qy*dy+qz*dz)*s2,s3=s*s2;
            const float f=s3*(M[j]*g0+.5f*s2*(along*g2-trace*g1)),k=-s3*s2*g1;
            ax+=f*dx+k*qx; ay+=f*dy+k*qy; az+=f*dz+k*qz;
            if(P) p+=s*(M[j]*c+.5f*s2*(along*g1-trace*g0));
        }
    }
    g[0]=ax; g[1]=ay; g[2]=az;
    if(P) phi=p;
}

// Forces on the particles for which on(i) holds. out: potentials, or nullptr
template<bool P,class On> void forces(World& w,On on,double* out) {
    I pairs=0,cells=0,done=0;
    const float L=float(w.L),cut=float(w.cut),big=w.fresh?.4f:w.widest;
    #pragma omp parallel reduction(+:pairs,cells,done)
    {
        Lists l;
        #pragma omp for schedule(dynamic,8)
        for(int b=0;b<int(w.group.size());b++) {
            const int from=w.group[b].first,to=w.group[b].second;
            int who[GROUP],many=0;
            double low[3]={1e30,1e30,1e30},high[3]={-1e30,-1e30,-1e30},mid[3];
            float least=1e30f,h=0,half[3];
            for(int i=from;i<to;i++) if(on(i)) {
                who[many++]=i;
                float s=0;
                for(int d=0;d<3;d++) {
                    low[d]=std::min(low[d],w.x[3*I(i)+d]);
                    high[d]=std::max(high[d],w.x[3*I(i)+d]);
                    const float g=w.near[3*I(i)+d]+w.far[3*I(i)+d];
                    s+=g*g;
                }
                least=std::min(least,s);
                h=std::max(h,w.soft[w.kind[i]]);
            }
            if(!many) continue;
            for(int d=0;d<3;d++) {
                mid[d]=.5*(low[d]+high[d]);
                half[d]=float(.5*(high[d]-low[d]));
            }
            const float allow=w.fresh?1e30f:w.open*std::sqrt(least);
            l.clear();
            const int last=int(w.node.size());
            for(int k=0;k<last;) {
                const Node& a=w.node[k];
                float t[3],r2=0;
                for(int d=0;d<3;d++) {
                    t[d]=float(a.c[d]-mid[d]);
                    t[d]=t[d]>.5f*L?float(a.c[d]-mid[d]-w.L):t[d]<-.5f*L?float(a.c[d]-mid[d]+w.L):t[d];
                    const float e=std::max(0.f,std::fabs(t[d])-half[d]);
                    r2+=e*e;
                }
                const float reach=cut+a.far;
                if(r2>reach*reach && a.far<.25f*L) { k=a.next; continue; }
                const float wide=std::max(a.h,h);
                // the first moments left out are the third ones: at most m far^3, over r^5 in the force
                if(a.count>1 && a.far*a.far<big*big*r2 && r2>wide*wide && a.m*a.far*a.far*a.far<allow*r2*r2*std::sqrt(r2)) {
                    l.cx.push_back(t[0]); l.cy.push_back(t[1]); l.cz.push_back(t[2]); l.cm.push_back(a.m);
                    for(int d=0;d<6;d++) l.q[d].push_back(a.q[d]);
                    k=a.next;
                } else if(a.leaf) {
                    for(I i=a.first;i<I(a.first)+a.count;i++) {
                        const double* x=&w.x[3*i];
                        float p[3];
                        for(int d=0;d<3;d++) {
                            double v=x[d]-mid[d];
                            p[d]=float(v>.5*w.L?v-w.L:v<-.5*w.L?v+w.L:v);
                        }
                        l.x.push_back(p[0]); l.y.push_back(p[1]); l.z.push_back(p[2]);
                        l.m.push_back(w.mass[w.kind[i]]); l.h.push_back(w.soft[w.kind[i]]);
                    }
                    k=a.next;
                } else k++;
            }
            for(int j=0;j<many;j++) {
                const I i=who[j];
                double phi=0;
                pull<P>(l,float(w.x[3*i]-mid[0]),float(w.x[3*i+1]-mid[1]),float(w.x[3*i+2]-mid[2]),
                        w.soft[w.kind[i]],w.alpha,&w.near[3*i],phi);
                if(P) out[i]=-phi;
            }
            pairs+=I(many)*I(l.x.size());
            cells+=I(many)*I(l.cx.size());
            done+=many;
        }
    }
    w.pairs+=pairs;
    w.cells+=cells;
    w.forces+=done;
    w.since+=done;
}

double expansion(double om,double a) { return std::sqrt(om/(a*a*a)+1-om); }

int wanted(const World& w,I i,double a,double width) {
    double g=0;
    for(int d=0;d<3;d++) {
        const double t=w.near[3*i+d]+w.far[3*i+d];
        g+=t*t;
    }
    // a third of the softening radius is the length of a Plummer sphere of the same depth
    const double step=expansion(w.om,a)*std::sqrt(2*w.eta*w.soft[w.kind[i]]/3*a*a*a/std::sqrt(g));
    return std::min(DEEPEST,std::max(0,int(std::ceil(std::log2(width/step)))));
}
}

API void use_threads(int threads) { omp_set_num_threads(threads); }

// x (3, n) in the box, u (3, n), kind (n) with mass and soft for each of `kinds`.
API World* world(I n,const double* x,const double* u,const unsigned char* kind,int kinds,const double* mass,const double* soft,
                 double length,double om,double split,double cut,double open,double widest,double eta) {
    World* w=new World;
    w->n=n; w->L=length; w->om=om; w->cut=cut; w->alpha=float(.5/split);
    w->open=float(open); w->widest=float(widest); w->eta=eta;
    w->x.resize(3*n); w->u.resize(3*n); w->near.assign(3*n,0.f); w->far.assign(3*n,0.f);
    w->kind.assign(kind,kind+n); w->rung.assign(n,0); w->id.resize(n);
    w->mass.assign(mass,mass+kinds); w->soft.assign(soft,soft+kinds);
    for(I i=0;i<n;i++) {
        w->id[i]=int(i);
        for(int d=0;d<3;d++) { w->x[3*i+d]=x[i+d*n]; w->u[3*i+d]=float(u[i+d*n]); }
    }
    build(*w);
    return w;
}

API void discard(World* w) { delete w; }

// Near part of the force on all particles. phi (n), in the order given at first, or nullptr
API void attract(World* w,double* phi) {
    build(*w);
    auto all=[](I) { return true; };
    if(w->fresh) {                                 // once without knowing how large the forces are
        forces<false>(*w,all,nullptr);
        w->fresh=false;
    }
    if(!phi) { forces<false>(*w,all,nullptr); return; }
    std::vector<double> p(w->n);
    forces<true>(*w,all,p.data());
    #pragma omp parallel for schedule(static)
    for(I i=0;i<w->n;i++) phi[w->id[i]]=p[i];
}

// Mass at the nodes of a mesh of m^3, each particle spread over 27 of them
API void deposit(const World* w,int m,double* out) {
    const I size=I(m)*m*m;
    const double scale=m/w->L;
    #pragma omp parallel
    {
        std::vector<double> own(size,0.);
        #pragma omp for schedule(static)
        for(I i=0;i<w->n;i++) {
            int at[3][3];
            double s[3][3];
            for(int d=0;d<3;d++) {
                const double t=w->x[3*i+d]*scale,o=std::floor(t+.5),f=t-o;
                for(int j=0;j<3;j++) at[d][j]=((int(o)+j-1)%m+m)%m;
                s[d][0]=.5*(.5-f)*(.5-f); s[d][1]=.75-f*f; s[d][2]=.5*(.5+f)*(.5+f);
            }
            const double mass=w->mass[w->kind[i]];
            for(int a=0;a<3;a++) for(int b=0;b<3;b++) for(int c=0;c<3;c++)
                own[(I(at[0][a])*m+at[1][b])*m+at[2][c]]+=mass*s[0][a]*s[1][b]*s[2][c];
        }
        #pragma omp for schedule(static)
        for(I k=0;k<size;k++) out[k]=0;
        #pragma omp critical
        for(I k=0;k<size;k++) out[k]+=own[k];
    }
}

// The field (3, m, m, m) at the particles becomes the far part of their force
API void gather(World* w,int m,const double* field) {
    const I size=I(m)*m*m;
    const double scale=m/w->L;
    #pragma omp parallel for schedule(static)
    for(I i=0;i<w->n;i++) {
        int at[3][3];
        double s[3][3],g[3]={0,0,0};
        for(int d=0;d<3;d++) {
            const double t=w->x[3*i+d]*scale,o=std::floor(t+.5),f=t-o;
            for(int j=0;j<3;j++) at[d][j]=((int(o)+j-1)%m+m)%m;
            s[d][0]=.5*(.5-f)*(.5-f); s[d][1]=.75-f*f; s[d][2]=.5*(.5+f)*(.5+f);
        }
        for(int a=0;a<3;a++) for(int b=0;b<3;b++) for(int c=0;c<3;c++) {
            const I k=(I(at[0][a])*m+at[1][b])*m+at[2][c];
            const double t=s[0][a]*s[1][b]*s[2][c];
            for(int d=0;d<3;d++) g[d]+=t*field[k+d*size];
        }
        for(int d=0;d<3;d++) w->far[3*i+d]=float(g[d]);
    }
}

API void kick(World* w,double by) {
    #pragma omp parallel for schedule(static)
    for(I i=0;i<3*w->n;i++) w->u[i]+=float(by*w->far[i]);
}

// From the scale factor a0 to a1 under the near part of the force. rungs (DEEPEST + 1) gets
// the number of particles on each step at the start
API int cycle(World* w,double a0,double a1,double again,I* rungs) {
    const int T=1<<DEEPEST,end=2*T;                // counted in halves of the shortest step
    const double width=std::log(a1/a0);
    std::vector<double> push(end+1),move(end+1);
    push[0]=move[0]=0;
    auto pace=[&](double l,double& p,double& q) {
        const double a=a0*std::exp(l),e=1/(a*expansion(w->om,a));
        p=e; q=e/a;
    };
    double p0,q0;
    pace(0,p0,q0);
    for(int k=0;k<end;k++) {
        const double s=width/end;
        double p1,q1,p2,q2;
        pace((k+.5)*s,p1,q1);
        pace((k+1)*s,p2,q2);
        push[k+1]=push[k]+s/6*(p0+4*p1+p2);
        move[k+1]=move[k]+s/6*(q0+4*q1+q2);
        p0=p2; q0=q2;
    }
    auto lift=[&](I i,double by) { for(int d=0;d<3;d++) w->u[3*i+d]+=float(by*w->near[3*i+d]); };
    I many[DEEPEST+1]={};
    #pragma omp parallel for schedule(static) reduction(+:many[:DEEPEST+1])
    for(I i=0;i<w->n;i++) {
        const int r=wanted(*w,i,a0,width);
        w->rung[i]=(unsigned char)r;
        many[r]++;
        lift(i,push[T>>r]);
    }
    if(rungs) std::copy(many,many+DEEPEST+1,rungs);
    for(int now=0;now<end;) {
        int r=DEEPEST;
        while(r>0 && !many[r]) r--;
        const int next=now+(end>>r);
        const double by=move[next]-move[now];
        #pragma omp parallel for schedule(static)
        for(I i=0;i<3*w->n;i++) w->x[i]+=by*w->u[i];
        now=next;
        // particles whose step ends here
        int top=0;
        while(top<DEEPEST && now%(end>>top)) top++;
        I due=0;
        for(int k=top;k<=DEEPEST;k++) due+=many[k];
        if(double(w->since+due)>again*double(w->n)) build(*w); else refit(*w);
        const unsigned char* rung=w->rung.data();
        forces<false>(*w,[=](I i) { return rung[i]>=top; },nullptr);
        const double a=a0*std::exp(width*now/end);
        I now_many[DEEPEST+1]={};
        #pragma omp parallel for schedule(static) reduction(+:now_many[:DEEPEST+1])
        for(I i=0;i<w->n;i++) {
            int s=w->rung[i];
            if(s>=top) {
                lift(i,push[now]-push[now-(T>>s)]);
                if(now<end) {
                    s=std::max(top,wanted(*w,i,a,width));
                    w->rung[i]=(unsigned char)s;
                    lift(i,push[now+(T>>s)]-push[now]);
                }
            }
            now_many[s]++;
        }
        std::copy(now_many,now_many+DEEPEST+1,many);
        w->substeps++;
    }
    return 0;
}

// Positions (3, n) in the box, velocities and both parts of the force in the order given at first
API void state(const World* w,double* x,double* u,double* near,double* far) {
    #pragma omp parallel for schedule(static)
    for(I i=0;i<w->n;i++) for(int d=0;d<3;d++) {
        const I to=w->id[i]+d*w->n;
        double v=w->x[3*i+d];
        v-=w->L*std::floor(v/w->L);
        if(x) x[to]=v<w->L?v:0;
        if(u) u[to]=w->u[3*i+d];
        if(near) near[to]=w->near[3*i+d];
        if(far) far[to]=w->far[3*i+d];
    }
}

// Trees built, steps, forces on a particle, pairs of particles, cells seen by particles
API void effort(const World* w,I* out) {
    out[0]=w->built; out[1]=w->substeps; out[2]=w->forces; out[3]=w->pairs; out[4]=w->cells;
}

// Clumps that hold together by their own gravity inside a group of particles, for
// validation/clumps.py. The method is that of SUBFIND (Springel et al. 2001, MNRAS 328, 726),
// written anew:
//
//   1  density at every particle from its nearest neighbours
//   2  from the densest particle down, each one joins the clump of its nearest denser
//      neighbours. Where two clumps meet, the smaller one becomes a candidate
//   3  from every candidate the particles go that are too fast for its gravity, until none is
//      left. What stays belongs to that clump and not to the larger one around it
//
// `widths` and `paint` draw particles as soft disks that are wide where few are around. The
// tree and the forces are those of tree.cpp.
#include "tree.cpp"

namespace {
struct Near { float r2; int i; };

// The k nearest particles of particle i (itself included), in order. bound: square of a
// radius that is known to hold them all
int nearest(const World& w,I i,int k,float bound,Near* best) {
    const double* x=&w.x[3*i];
    int have=0;
    const int last=int(w.node.size());
    for(int n=0;n<last;) {
        const Node& a=w.node[n];
        const double p=x[0]-a.c[0],q=x[1]-a.c[1],r=x[2]-a.c[2];
        const float d=float(std::sqrt(p*p+q*q+r*r))-a.far;
        if(d>0 && d*d>bound) { n=a.next; continue; }
        if(!a.leaf) { n++; continue; }
        for(I j=a.first;j<I(a.first)+a.count;j++) {
            const double *y=&w.x[3*j],s=x[0]-y[0],t=x[1]-y[1],u=x[2]-y[2];
            const float r2=float(s*s+t*t+u*u);
            if(r2>bound) continue;
            int m=have<k?have++:k-1;
            for(;m>0 && best[m-1].r2>r2;m--) best[m]=best[m-1];
            best[m]={r2,int(j)};
            if(have==k) bound=std::min(bound,best[k-1].r2);
        }
        n=a.next;
    }
    return have;
}

World* isolated(I n,const double* x,double mass,double soft) {
    // open space: the images of the box are far away and nothing is left to the mesh
    double low[3]={1e30,1e30,1e30},high[3]={-1e30,-1e30,-1e30},wide=0;
    for(int d=0;d<3;d++) {
        for(I i=0;i<n;i++) { low[d]=std::min(low[d],x[3*i+d]); high[d]=std::max(high[d],x[3*i+d]); }
        wide=std::max(wide,high[d]-low[d]);
    }
    World* w=new World;
    w->n=n; w->L=4*wide+1e-9; w->om=0; w->cut=1e9; w->alpha=0; w->open=.01f; w->widest=.6f; w->eta=0;
    w->x.resize(3*n); w->u.assign(3*n,0.f); w->near.assign(3*n,0.f); w->far.assign(3*n,0.f);
    w->kind.assign(n,0); w->rung.assign(n,0); w->id.resize(n);
    w->mass={float(mass)}; w->soft={float(3*soft)};
    for(I i=0;i<n;i++) {
        w->id[i]=int(i);
        for(int d=0;d<3;d++) w->x[3*i+d]=x[3*i+d]-low[d]+1.5*wide;
    }
    build(*w);
    return w;
}

// Potential of each of n particles in the gravity of all of them, for a mass m each
void depth(I n,const double* x,double m,double soft,double* phi) {
    if(n>3000) {
        World* w=isolated(n,x,m,soft);
        attract(w,phi);
        delete w;
        return;
    }
    const double b=1/(3*soft);
    #pragma omp parallel for schedule(static) if(n>400)
    for(I i=0;i<n;i++) {
        double p=0;
        #pragma omp simd reduction(+:p)
        for(I j=0;j<n;j++) {
            const double s=x[3*i]-x[3*j],t=x[3*i+1]-x[3*j+1],u=x[3*i+2]-x[3*j+2];
            const double r=std::sqrt(s*s+t*t+u*u+1e-60),v=r*b;
            const double w=(((-3*v+15)*v-28)*v+21)*v*v*v*v-7*v*v+3;
            p+=v<1?w*b:1/r;
        }
        phi[i]=-m*p;
    }
}
}

// Clumps among n particles of one mass each.
//   x, v (n, 3)  positions and velocities, H the expansion per length
//   m            G times the mass of one: a point pulls with m / r^2
//   dense, link  neighbours for the density, and to look for denser ones
//   least        smallest number of particles of a clump
//   rho (n)      gets the density in particles per volume
//   owner (n)    gets the number of the clump of each particle, -1 for none
//   energy (n)   gets potential plus kinetic energy inside the clump
//   out (most, 8) members, place of the lowest potential, mean velocity, 0
// Returns the number of clumps, in the order in which they were found: the whole comes last.
API int clumps(I n,const double* x,const double* v,double H,double m,double soft,int dense,int link,int least,
               double* rho,int* owner,double* energy,int most,double* out) {
    if(n<=dense) return 0;
    World* w=isolated(n,x,m,soft);
    // everything in the order of the tree from here on; id leads back
    const std::vector<int>& id=w->id;
    std::vector<int> side(n*I(link));
    std::vector<float> thick(n);
    const float far=float(w->L*w->L);
    #pragma omp parallel
    {
        std::vector<Near> best(std::max(dense,link+1));
        #pragma omp for schedule(static)
        for(I g=0;g<I(w->group.size());g++) {
            float reach=0;                         // distance of the last neighbour of the particle before
            for(I i=w->group[g].first;i<w->group[g].second;i++) {
                float bound=far;
                if(reach>0) {
                    double s=0;
                    for(int d=0;d<3;d++) s+=(w->x[3*i+d]-w->x[3*i-3+d])*(w->x[3*i+d]-w->x[3*i-3+d]);
                    bound=float((reach+std::sqrt(s))*(reach+std::sqrt(s))*1.00001);
                }
                const int have=nearest(*w,i,int(best.size()),bound,best.data());
                reach=std::sqrt(best[have-1].r2);
                const double h=std::sqrt(best[dense-1].r2);
                double sum=0;
                for(int j=0;j<dense;j++) {         // cubic spline that ends at the last neighbour
                    const double q=std::sqrt(best[j].r2)/h;
                    sum+=q<.5?1-6*q*q+6*q*q*q:2*(1-q)*(1-q)*(1-q);
                }
                thick[i]=float(sum*8/(3.14159265358979*h*h*h));
                for(int j=0,k=0;k<link;j++) if(best[j].i!=i || j>=link) side[i*link+k++]=best[j].i;
            }
        }
    }
    std::vector<int> down(n);
    std::iota(down.begin(),down.end(),0);
    __gnu_parallel::sort(down.begin(),down.end(),[&](int a,int b) { return thick[a]!=thick[b]?thick[a]>thick[b]:a<b; });
    // chains of particles: a clump that joins another is hung on whole
    std::vector<int> head(n,-1),next(n,-1),tail(n),length(n);
    std::vector<std::pair<int,int>> candidate;     // first particle and length of its chain
    auto top=[&](int i) {                          // the clump a particle is in now
        while(head[i]!=i) { head[i]=head[head[i]]; i=head[i]; }
        return i;
    };
    std::vector<int> begin(n);                     // first particle of the chain of a clump
    for(int i:down) {
        int near[2],many=0;
        for(int k=0;k<link && many<2;k++) {
            const int j=side[I(i)*link+k];
            if(thick[j]>thick[i] || (thick[j]==thick[i] && j<i)) near[many++]=j;
        }
        if(!many) {
            head[i]=i; begin[i]=i; tail[i]=i; length[i]=1;
            continue;
        }
        int a=top(near[0]);
        if(many==2) {
            int b=top(near[1]);
            if(a!=b) {
                if(length[a]<length[b]) std::swap(a,b);
                if(length[b]>=least) candidate.push_back({begin[b],length[b]});
                next[tail[a]]=begin[b];
                tail[a]=tail[b];
                length[a]+=length[b];
                head[b]=a;
            }
        }
        head[i]=a;
        next[tail[a]]=i;
        tail[a]=i;
        length[a]++;
    }
    // what never met: the whole group once more, whatever its parts
    std::vector<int> root;
    for(int i=0;i<n;i++) if(head[i]==i) root.push_back(i);
    std::sort(root.begin(),root.end(),[&](int a,int b) { return length[a]!=length[b]?length[a]<length[b]:a<b; });
    for(int r:root) if(length[r]>=least) candidate.push_back({begin[r],length[r]});

    std::vector<int> of(n,-1);
    for(I i=0;i<n;i++) energy[i]=0;
    int found=0;
    std::vector<int> who;
    std::vector<double> p,e,phi;
    std::vector<int> rank;
    for(const auto& c:candidate) {
        who.clear();
        for(int j=0,i=c.first;j<c.second;j++,i=next[i]) if(of[i]<0) who.push_back(i);
        double at[3]={0,0,0},mean[3]={0,0,0};
        while(I(who.size())>=least) {
            const I k=I(who.size());
            p.resize(3*k); phi.resize(k); e.resize(k);
            for(I j=0;j<k;j++) for(int d=0;d<3;d++) p[3*j+d]=w->x[3*I(who[j])+d];
            depth(k,p.data(),m,soft,phi.data());
            const I low=std::min_element(phi.begin(),phi.end())-phi.begin();
            for(int d=0;d<3;d++) at[d]=p[3*low+d];
            // the mean of the members would be pulled by fast ones that pass, so take the deeper half
            rank.resize(k);
            std::iota(rank.begin(),rank.end(),0);
            std::nth_element(rank.begin(),rank.begin()+k/2,rank.end(),[&](int a,int b) { return phi[a]!=phi[b]?phi[a]<phi[b]:a<b; });
            for(int d=0;d<3;d++) {
                mean[d]=0;
                for(I j=0;j<=k/2;j++) mean[d]+=v[3*I(id[who[rank[j]]])+d];
                mean[d]/=double(k/2+1);
            }
            I loose=0;
            for(I j=0;j<k;j++) {
                double s=0;
                for(int d=0;d<3;d++) {
                    const double t=v[3*I(id[who[j]])+d]-mean[d]+H*(p[3*j+d]-at[d]);
                    s+=t*t;
                }
                e[j]=phi[j]+m/(3*soft)*3+.5*s;     // without the particle's own pull
                loose+=e[j]>=0;
            }
            if(!loose) break;
            // at most a quarter goes at once, because each one that goes lifts the others
            double limit=0;
            if(loose>k/4+1) {
                std::vector<double> q(e);
                std::nth_element(q.begin(),q.begin()+(k-k/4-1),q.end());
                limit=q[k-k/4-1];
            }
            I kept=0;
            for(I j=0;j<k;j++) if(e[j]<limit) { who[kept]=who[j]; kept++; }
            who.resize(kept);
        }
        if(I(who.size())<least) continue;
        for(std::size_t j=0;j<who.size();j++) {
            of[who[j]]=found;
            energy[id[who[j]]]=e[j];
        }
        if(found<most) {
            double* o=out+8*I(found);
            o[0]=double(who.size());
            // back from the frame of the tree, by the offset of the first particle
            for(int d=0;d<3;d++) { o[1+d]=at[d]-w->x[3*I(who[0])+d]+x[3*I(id[who[0]])+d]; o[4+d]=mean[d]; }
            o[7]=0;
        }
        found++;
    }
    #pragma omp parallel for schedule(static)
    for(I i=0;i<n;i++) { rho[id[i]]=thick[i]; owner[id[i]]=of[i]; }
    delete w;
    return found;
}

// Distance h (n) of each of n particles at x (n, 3) to its k-th nearest one, itself included
API void widths(I n,const double* x,int k,double* h) {
    World* w=isolated(n,x,1,1);
    #pragma omp parallel
    {
        std::vector<Near> best(k);
        #pragma omp for schedule(dynamic,64)
        for(I g=0;g<I(w->group.size());g++) {
            float reach=0;
            for(I i=w->group[g].first;i<w->group[g].second;i++) {
                float bound=float(w->L*w->L);
                if(reach>0) {
                    double s=0;
                    for(int d=0;d<3;d++) s+=(w->x[3*i+d]-w->x[3*i-3+d])*(w->x[3*i+d]-w->x[3*i-3+d]);
                    bound=float((reach+std::sqrt(s))*(reach+std::sqrt(s))*1.00001);
                }
                const int have=nearest(*w,i,k,bound,best.data());
                reach=std::sqrt(best[have-1].r2);
                h[w->id[i]]=reach;
            }
        }
    }
    delete w;
}

// Adds n disks to a picture of side^2 cells. x, y: middle and h: radius, in cells from the
// corner. Each spreads its weight m as (1 - r^2 / h^2)^2, over one cell around it at least
API void paint(I n,const double* x,const double* y,const double* h,const double* m,int side,double* out) {
    const I size=I(side)*side;
    #pragma omp parallel
    {
        std::vector<double> own(size,0.);
        #pragma omp for schedule(dynamic,1024)
        for(I i=0;i<n;i++) {
            const double r=std::max(h[i],1.);
            if(x[i]+r<0 || y[i]+r<0 || x[i]-r>side || y[i]-r>side) continue;
            const int a0=int(std::floor(x[i]-r)),a1=int(std::ceil(x[i]+r)),b0=int(std::floor(y[i]-r)),b1=int(std::ceil(y[i]+r));
            const auto shade=[&](int a,int b) {
                const double p=a+.5-x[i],q=b+.5-y[i],t=1-(p*p+q*q)/(r*r);
                return t>0?t*t:0.;
            };
            double sum=3.14159265358979*r*r/3;
            if(r<4) {                              // so few cells do not add up to the integral
                sum=0;
                for(int a=a0;a<a1;a++) for(int b=b0;b<b1;b++) sum+=shade(a,b);
            }
            const double c=m[i]/sum;
            for(int a=std::max(a0,0);a<std::min(a1,side);a++) for(int b=std::max(b0,0);b<std::min(b1,side);b++)
                own[I(a)*side+b]+=c*shade(a,b);
        }
        #pragma omp critical
        for(I k=0;k<size;k++) out[k]+=own[k];
    }
}

// A galaxy in the middle of a halo, for validation/galaxy.py, on top of the gravity in tree.cpp.
//
// The galaxy is a rigid body made of flat and round pieces with one centre. Every particle
// feels its pull at each of its own steps. The body in turn feels the pull of all particles on
// it, so that it moves with the halo and comes to rest in the middle of it by itself. Its mass
// and its size follow tables over ln a.
//
// Units are those of tree.cpp. The body is not on the mesh: particles feel all of its pull
// directly. The near part of their pull on it is the reaction to that, faded as in tree.cpp,
// and the far part comes from the mesh, as it does for them.
#include "tree.cpp"

namespace {
constexpr int BLOCK=256;

struct Piece { double mass,wide,high; };           // a disk, or a ball with the core `wide` where high < 0

struct Body {
    double x[3],u[3],near[3]={0,0,0},far[3]={0,0,0},axis[3],soft;
    std::vector<Piece> piece;                      // shares of the mass, lengths in units of `size`
    double from,step;                              // the tables: first ln a, and how far apart they are
    std::vector<double> mass,size;
};

double at(const Body& b,const std::vector<double>& v,double a) {
    const double t=std::min(std::max((std::log(a)-b.from)/b.step,0.),double(v.size()-1));
    const int k=std::min(int(t),int(v.size())-2);
    return v[k]+(t-k)*(v[k+1]-v[k]);
}

// Pull of a body of mass 1 on points that lie at d (3, BLOCK) from its centre
void pull_of(const Body& b,double size,int n,const double (*d)[BLOCK],double (*g)[BLOCK]) {
    double z[BLOCK],z2[BLOCK],plane[BLOCK],in[BLOCK],up[BLOCK];
    const double soft=b.soft*b.soft,*e=b.axis;
    #pragma omp simd
    for(int i=0;i<n;i++) {
        z[i]=d[0][i]*e[0]+d[1][i]*e[1]+d[2][i]*e[2];
        z2[i]=z[i]*z[i];
        plane[i]=std::max(0.,d[0][i]*d[0][i]+d[1][i]*d[1][i]+d[2][i]*d[2][i]-z2[i]);
        in[i]=up[i]=0;
    }
    for(const Piece& p:b.piece) {
        const double m=p.mass,w=p.wide*size;
        if(p.high<0) {                             // Hernquist
            #pragma omp simd
            for(int i=0;i<n;i++) {
                const double r=std::sqrt(plane[i]+z2[i]+soft),f=m/(r*(r+w)*(r+w));
                in[i]+=f;
                up[i]+=f;
            }
        } else {                                   // Miyamoto and Nagai
            const double h2=p.high*size*p.high*size+soft;
            #pragma omp simd
            for(int i=0;i<n;i++) {
                const double s=std::sqrt(z2[i]+h2),t=w+s,q=1/std::sqrt(plane[i]+t*t),f=m*q*q*q;
                in[i]+=f;
                up[i]+=f*t/s;
            }
        }
    }
    for(int k=0;k<3;k++) {
        #pragma omp simd
        for(int i=0;i<n;i++) g[k][i]=-in[i]*(d[k][i]-z[i]*e[k])-up[i]*z[i]*e[k];
    }
}

inline double wrap(double d,double L) { return d>.5*L?d-L:d<-.5*L?d+L:d; }

// Adds the pull of the body to the near force on the particles for which on(i) holds
template<class On> void press(World& w,const Body& b,double a,On on) {
    const double mass=at(b,b.mass,a),size=at(b,b.size,a);
    #pragma omp parallel
    {
        double d[3][BLOCK],g[3][BLOCK];
        I who[BLOCK];
        int many=0;
        auto flush=[&]() {
            pull_of(b,size,many,d,g);
            for(int i=0;i<many;i++) for(int k=0;k<3;k++) w.near[3*who[i]+k]+=float(mass*g[k][i]);
            many=0;
        };
        #pragma omp for schedule(static) nowait
        for(I i=0;i<w.n;i++) {
            if(!on(i)) continue;
            for(int k=0;k<3;k++) d[k][many]=wrap(w.x[3*i+k]-b.x[k],w.L);
            who[many++]=i;
            if(many==BLOCK) flush();
        }
        if(many) flush();
    }
}

// The near force of all particles on the body
void answer(const World& w,Body& b,double a) {
    const double size=at(b,b.size,a),cut=w.cut*w.cut;
    double sx=0,sy=0,sz=0;
    #pragma omp parallel reduction(+:sx,sy,sz)
    {
        double d[3][BLOCK],g[3][BLOCK],m[BLOCK];
        int many=0;
        auto flush=[&]() {
            pull_of(b,size,many,d,g);
            for(int i=0;i<many;i++) { sx-=m[i]*g[0][i]; sy-=m[i]*g[1][i]; sz-=m[i]*g[2][i]; }
            many=0;
        };
        #pragma omp for schedule(static) nowait
        for(I i=0;i<w.n;i++) {
            double q[3],r2=0;
            for(int k=0;k<3;k++) { q[k]=wrap(w.x[3*i+k]-b.x[k],w.L); r2+=q[k]*q[k]; }
            if(r2>cut) continue;
            const float u=w.alpha*float(std::sqrt(r2)),e=fade(u*u);
            for(int k=0;k<3;k++) d[k][many]=q[k];
            m[many++]=w.mass[w.kind[i]]*double(fringe(u,e)+ROOT*u*e);
            if(many==BLOCK) flush();
        }
        if(many) flush();
    }
    b.near[0]=sx; b.near[1]=sy; b.near[2]=sz;
}
}

// A body at x with the speed u. pieces (many, 3): share of the mass, and its lengths in units of the size; a height
// below 0 makes it a ball. mass, size (rows): at ln a = from, from + step ...
API Body* body(const double* x,const double* u,const double* axis,int many,const double* pieces,double soft,
               int rows,double from,double step,const double* mass,const double* size) {
    Body* b=new Body;
    std::copy(x,x+3,b->x); std::copy(u,u+3,b->u); std::copy(axis,axis+3,b->axis);
    b->soft=soft; b->from=from; b->step=step;
    b->mass.assign(mass,mass+rows); b->size.assign(size,size+rows);
    for(int k=0;k<many;k++) b->piece.push_back({pieces[3*k],pieces[3*k+1],pieces[3*k+2]});
    return b;
}

API void forget(Body* b) { delete b; }

// Place, a^2 dx/dt, and both parts of the force on the body (12)
API void where(const Body* b,double* out) {
    for(int k=0;k<3;k++) { out[k]=b->x[k]; out[3+k]=b->u[k]; out[6+k]=b->near[k]; out[9+k]=b->far[k]; }
}

// Pull of the body on the points d (3, n) from its centre
API void feel(const Body* b,double a,I n,const double* d,double* g) {
    double p[3][BLOCK],q[3][BLOCK];
    const double mass=at(*b,b->mass,a),size=at(*b,b->size,a);
    for(I from=0;from<n;from+=BLOCK) {
        const int many=int(std::min(I(BLOCK),n-from));
        for(int k=0;k<3;k++) std::copy(d+k*n+from,d+k*n+from+many,p[k]);
        pull_of(*b,size,many,p,q);
        for(int k=0;k<3;k++) for(int i=0;i<many;i++) g[k*n+from+i]=mass*q[k][i];
    }
}

// Adds the body to the near forces that `attract` has found
API void hold(World* w,Body* b,double a) {
    press(*w,*b,a,[](I) { return true; });
    answer(*w,*b,a);
}

// The field (3, m, m, m) at the body, as in gather
API void gather_body(const World* w,Body* b,int m,const double* field) {
    const I size=I(m)*m*m;
    int node[3][3];
    double s[3][3];
    for(int d=0;d<3;d++) {
        const double t=b->x[d]*m/w->L,o=std::floor(t+.5),f=t-o;
        for(int j=0;j<3;j++) node[d][j]=((int(o)+j-1)%m+m)%m;
        s[d][0]=.5*(.5-f)*(.5-f); s[d][1]=.75-f*f; s[d][2]=.5*(.5+f)*(.5+f);
        b->far[d]=0;
    }
    for(int p=0;p<3;p++) for(int q=0;q<3;q++) for(int r=0;r<3;r++)
        for(int d=0;d<3;d++) b->far[d]+=s[0][p]*s[1][q]*s[2][r]*field[(I(node[0][p])*m+node[1][q])*m+node[2][r]+d*size];
}

API void kick_body(Body* b,double by) { for(int k=0;k<3;k++) b->u[k]+=by*b->far[k]; }

// `cycle` of tree.cpp with the body, which takes the shortest step of all particles
API int cycle_with(World* w,Body* b,double a0,double a1,double again,I* rungs) {
    const int T=1<<DEEPEST,end=2*T;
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
        const int next=now+(end>>r),half=now+(T>>r);
        const double by=move[next]-move[now];
        for(int k=0;k<3;k++) {
            b->u[k]+=(push[half]-push[now])*b->near[k];
            b->x[k]+=by*b->u[k];
        }
        #pragma omp parallel for schedule(static)
        for(I i=0;i<3*w->n;i++) w->x[i]+=by*w->u[i];
        now=next;
        int top=0;
        while(top<DEEPEST && now%(end>>top)) top++;
        I due=0;
        for(int k=top;k<=DEEPEST;k++) due+=many[k];
        if(double(w->since+due)>again*double(w->n)) build(*w); else refit(*w);
        for(int k=0;k<3;k++) b->x[k]-=w->L*std::floor(b->x[k]/w->L);
        const unsigned char* rung=w->rung.data();
        const double a=a0*std::exp(width*now/end);
        forces<false>(*w,[=](I i) { return rung[i]>=top; },nullptr);
        press(*w,*b,a,[=](I i) { return rung[i]>=top; });
        answer(*w,*b,a);
        for(int k=0;k<3;k++) b->u[k]+=(push[next]-push[half])*b->near[k];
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

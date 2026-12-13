// Verification of a continuum dual bound. All coefficient units are one millionth.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <cmath>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
namespace certificate {
using std::min;
using std::max;
using std::array;
using std::vector;
using z64=std::int64_t;
using z128=__int128_t;
constexpr int unit=1000000;
constexpr int pi_a=355,pi_b=113;
constexpr int target=1840000;
static void require(bool v,const char *msg) {
    if(!v) throw std::runtime_error(msg);
}
static int read(std::istream &in, int lo,int hi) {
    int a=0;
    require(bool(in>>a)&&a>=lo&&a<=hi,"missing or out-of-range integer");
    return a;
}
static z64 down(z128 a,z64 b) {
    return a>=0?z64(a/b):-z64((b-1-a)/b);
}
static z64 up(z128 a,z64 b) {
    return z64((a+b-1)/b);
}
static z64 root2(z64 x) {
    z64 l=0,h=1LL<<30;
    while(l+1<h) {
        z64 t=(l+h)/2;
        if(t*t<x) l=t; else h=t;
    }
    return x?h:0;
}
static int penalty(z128 x,z128 m,bool cube) {
    int low=-1,high=100*unit;
    auto ok=[&](z128 t){return m*t*t*(cube?t:1)>=x;};
    require(ok(high),"penalty too large");
    while(high-low>1) {
        int t=low+(high-low)/2;
        if(ok(t)) high=t; else low=t;
    }
    return high;
}
struct Table {
    int K,R;
    vector<z64> v,F;
    Table(int knots,int scale,vector<z64> values):K(knots),R(scale),v(std::move(values)),F(K+1) {
        for(int i=0;i<=K;++i)require(std::abs(v[i])<=4000000000LL,"large ordinate");
        require(z128(2)*K*R*R*4000000000LL<(z128(1)<<61),"integral overflow guard");
        for(int i=0;i<K;++i)F[i+1]=F[i]+z64(R)*R*(v[i]+v[i+1]);
    }
    int segment(int r) const {return min(K-1,r/R);}
    z64 value(int r) const { // R times the value at t=r/R, in knot coordinates [0,K]
        int i=segment(r);
        return R*v[i]+(r-R*i)*(v[i+1]-v[i]);
    }
    z64 prim(int r) const { // 2 R^2 times the integral in knot coordinates [0,r/R]
        int i=segment(r);
        z64 a=r-R*i;
        return F[i]+a*(2*R*v[i]+a*(v[i+1]-v[i]));
    }
    z64 slope(int r) const {int i=segment(r);return v[i+1]-v[i];}
};
struct Box {int x0,x1,y0,y1;};
struct Tile {
    int g[5]; // Corners in cyclic order from the lower left, then the center
};
constexpr int xs[]={-1,1,1,-1,0},ys[]={-1,-1,1,1,0};
struct Dual {
    int N,B,K,m,M,k,R,cap=0,energy=0,lambda;
    vector<int> caps[4];
    vector<Table> C[2],P[2];
    vector<Tile> data;
    Dual(std::istream &in,int mesh):m(mesh),M(2*m) {
        lambda=read(in,10,50);
        profile(in);
        auto G=std::move(data);
        auto ux=caps[0],uy=caps[1];
        for(auto &v:caps)v.clear();
        for(auto &v:P)v.clear();
        for(auto &v:C)v.clear();
        int term=cap+energy;
        profile(in);
        require(caps[0]==ux&&caps[1]==uy,"expected common coordinate weights");
        for(int i=0;i<m*m;++i)for(int r=0;r<5;++r){
            int a=G[i].g[r],b=data[i].g[r];
            data[i].g[r]=max({0,a,a+2*b});
        }
        cap+=term;
    }
    void profile(std::istream &in){
        N=read(in,1,64);B=read(in,1,96);K=read(in,1,96);
        require(m>=16&&m<=512&&m%N==0,"bad mesh");
        int g=std::gcd(K,B*M);
        k=K/g;R=M*B/g;
        require(k<=4&&R<=4096,"large coordinate denominator");
        z64 c=0;
        for(int i=0;i<4;++i){
            int n=i<2?N:2*N;
            for(int j=0;j<=n;++j) {
                int a=read(in,0,2*unit);
                require(i<2||a==0,"unexpected diagonal multiplier");
                c+=(j==0||j==n?1:2)*a;
                caps[i].push_back(a);
            }
        }
        cap=int(up(c,N));
        z128 total=0;
        constexpr int refinements=16,factor=16384;
        for(int chart=0;chart<2;++chart)for(int b=0;b<B;++b){
            vector<z64> w(K+1),p(K+1),v(K+1);
            for(auto &a:w) a=read(in,0,2*unit);
            for(int i=1;i<K;++i) {
                z64 jump=w[i-1]+w[i+1]-2*w[i];
                p[i+1]=2*p[i]-p[i-1]+max<z64>(0,jump);
            }
            for(int i=0;i<=K;++i) v[i]=w[i]-p[i];
            P[chart].emplace_back(K,R,std::move(p));
            C[chart].emplace_back(K,R,std::move(v));
            for(int j=0;j<K;++j)for(int i=0;i<=refinements;++i) {
                z64 t=(refinements-i)*w[j]+i*w[j+1];
                z64 r=root2(t*factor*factor);
                total+=t*r*(i==0||i==refinements?1:2);
            }
        }
        z64 area=up(total,z64(B)*K*2*refinements*64*factor);
        energy=penalty(z128(400)*pi_a*pi_a*area*area,z128(27)*lambda*pi_b*pi_b*unit,false);
        build();
    }
    int axis(int i,int t) const {
        int step=M/N,n=(int)caps[i].size()-1;
        int j=min(t/step,n-1),d=t-j*step;
        return ((step-d)*caps[i][j]+d*caps[i][j+1])/step;
    }
    // All coordinates are integers with denominator M=2m.
    z64 concave(int chart,int x,int y) const {
        int a=chart?M-y:y;
        int D=k*(a-x),H=std::abs(D);
        int A=x*k*B;
        z128 val=0;
        for(int b=0;b<B;++b,A+=D) {
            const auto &f=C[chart][b];
            if(H) val+=D>0?f.prim(A+D)-f.prim(A):f.prim(A)-f.prim(A+D);
            else val+=2*f.value(A);
        }
        return down(val,z64(2)*R*max(H,1)*B);
    }
    void tangent(int chart,int x,int y,z64 *values) const {
        int a=chart?M-y:y,D=k*(a-x),H=std::abs(D);
        int A=x*k*B;
        z128 val=0,dx=0,dy=0;
        for(int b=0;b<B;++b,A+=D){
            const auto &f=P[chart][b];
            if(H) {
                z64 I=D>0?f.prim(A+D)-f.prim(A):f.prim(A)-f.prim(A+D);
                z64 end=f.value(A+D);
                z128 d0=z128(2)*H*(end-f.value(A)),d1=z128(2)*H*end-I;
                val+=z128(H)*I;
                dx+=(D>0?k:-k)*((B-b)*d0-d1);
                dy+=(D>0?k:-k)*(b*d0+d1);
            } else {
                val+=2*f.value(A);
                dx+=k*(2*(B-b)-1)*f.slope(A);
                dy+=k*(2*b+1)*f.slope(A);
            }
        }
        if(chart)dy=-dy;
        z64 den=z64(2)*R*max(1,H*H)*B;
        for(int j=0;j<5;++j)values[j]+=down(val+xs[j]*dx+ys[j]*dy,den);
    }
    z64 base(int x,int y) const {
        return axis(0,x)+axis(1,y)+axis(2,x-y+M)+axis(3,x+y)+concave(0,x,y)+concave(1,x,y);
    }
    void build() {
        data.resize(m*m);
        vector<z64> grid((m+1)*(m+1));
        for(int y=0;y<=m;++y)for(int x=0;x<=m;++x)
            grid[y*(m+1)+x]=base(2*x,2*y);
        for(int y=0;y<m;++y)for(int x=0;x<m;++x){
            z64 a[5]={};
            int X=2*x+1,Y=2*y+1;
            tangent(0,X,Y,a);tangent(1,X,Y,a);
            auto &t=data[y*m+x];
            for(int i=0;i<5;++i){
                z64 v=i==4?base(X,Y):grid[((Y+ys[i])/2)*(m+1)+(X+xs[i])/2];
                z64 loss=unit-v-a[i];
                require(-32*unit<=loss&&loss<=2*unit,"large pointwise error");
                t.g[i]=int(loss);
            }
        }
    }
    int envelope(const Box &Q, int S,vector<int> &z) const;
    int bound(const Box &Q,int S) const {
        vector<int> z;
        int v=envelope(Q,S,z);
        return int(up(z128(cap+energy+v)*50,100-lambda));
    }
};
}

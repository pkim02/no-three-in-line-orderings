// Independent check by clipping straight segments at the knots of each
// projection weight.  This program shares only its data file with check.cpp.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
namespace replay {
using I = int64_t;
using Big = __int128_t;
constexpr I D=1000000, Q=4096, num=31415927,den=10000000;
constexpr int goal=1840000;
static void verify(bool condition,const char *reason) {
    if(!condition){cerr<<"REJECTED: "<<reason<<"\n";exit(1);}
}
static ifstream file;
static int get(int lo,int hi){
    int x;
    verify((file>>x)&&x>=lo&&x<=hi,"integer outside format");
    return x;
}
static I ceiling(Big x,Big y){return (x+y-1)/y;}
static I sqrt_up(I n) {
    if(!n)return 0;
    I u=n,d=u/2+1;
    while(d<u){u=d;d=(u+n/u)/2;}
    return u+(u*u<n);
}
template<typename F>
static int upper(F satisfies) {
    int a=-1,b=25*D;
    verify(satisfies(Big(b)),"individual cost too high");
    while(b-a>1){
        int c=(a+b)/2;
        if(satisfies(Big(c))) b=c; else a=c;
    }
    return b;
}
struct Pixel {int G[5];};
struct Model {
    int m,S,N,B,K,H,R,k;
    vector<int> u[4];
    vector<vector<int>> w;
    int cost,lambda;
    vector<Pixel> field;
    // Each projection is (A+v*s)/R in knot units, 0 <= s <= 1.
    // The unscaled point coordinates in this routine have denominator H=2m.
    I project(int x,int y,int offset) const {
        I A=k*x*B,v=k*(y-x);
        I total=0;
        for(int b=0;b<B;++b,A+=v){
            const auto &f=w[b+offset];
            I a=min(A,A+v),d=max(A,A+v);
            if(a==d){
                int j=min(int(a/R),K-1);
                total+=2*(R*I(f[j])+(a-R*j)*(f[j+1]-f[j]));
            }else while(a<d){
                int j=a/R;
                I r=min(d,I(R)*(j+1));
                I endpoints=2*I(R)*f[j]+(a+r-2*I(R)*j)*(f[j+1]-f[j]);
                total+=(r-a)*endpoints;
                a=r;
            }
        }
        return total/(2*I(R)*B*max<I>(1,abs(v)));
    }
    // For a corner v and the cell center c, subtract the positive slope
    // changes crossed when moving from c to v. Only one affine inequality
    // in the interpolation variable s needs to be clipped for each hinge.
    static I cut(int A,int v,I L) { // length-coordinate of the clipped zero
        return clamp<I>(-I(A)*(L/v),0,L);
    }
    static I active(int a,int d,int sensor,int slope,I L) {
        // 2 L^2 times the integral of (a+d*s) on sensor+slope*s >= 0
        const I full=(2*I(a)+d)*L*L;
        if(sensor>=0 && sensor+slope>=0)return full;
        if(sensor<=0 && sensor+slope<=0)return 0;
        const I h=cut(sensor,slope,L);
        const I left=(2*I(a)*L+d*h)*h;
        return slope>0?full-left:left;
    }
    int correction(int x,int y,int X,int Y,int offset) const {
        int dv=k*(Y-X),dc=k*(y-x),av=k*B*X,ac=k*B*x;
        I L=I(max(1,abs(dv)))*max(1,abs(dc));
        Big amount=0;
        for(int b=0;b<B;++b,av+=dv,ac+=dc) {
            const auto &f=w[b+offset];
            int lo=min(av+min(0,dv),ac+min(0,dc));
            int hi=max(av+max(0,dv),ac+max(0,dc));
            int begin=max(1,(lo+R-1)/R),end=min(hi/R,K-1);
            for(int j=begin;j<=end;++j){
                int jump=f[j+1]+f[j-1]-2*f[j];
                if(jump<=0)continue;
                int a=av-j*R,c=ac-j*R;
                I loss=active(a,dv,a,dv,L)-active(a,dv,c,dc,L);
                verify(loss>=0,"negative hinge residual");
                amount+=Big(loss)*jump;
            }
        }
        I result=ceiling(amount,Big(2)*L*L*R*B);
        verify(result<=100*D,"hinge correction too large");
        return int(result);
    }
    I base(int x,int y) const {
        I c=project(x,y,0)+project(x,H-y,B);
        int a[]={x,y,x+H-y,x+y};
        for(int j=0;j<4;++j){
            I pos=a[j]*N;
            size_t i=pos/H;
            if(i+1==u[j].size()) c+=u[j][i];
            else c+=((H-pos%H)*u[j][i]+(pos%H)*u[j][i+1])/H;
        }
        return D-c;
    }
    void build() {
        int row=m+1;
        vector<I> bases(row*row);
        for(int i=0;i<=m;++i)for(int j=0;j<=m;++j)
            bases[i*row+j]=base(2*i,2*j);
        field.resize(m*m);
        for(int i=0;i<m;++i)for(int j=0;j<m;++j){
            int x=2*i+1,y=2*j+1;
            auto &a=field[i*m+j];
            a.G[4]=int(base(x,y));
            verify(a.G[4]>=-32*D,"center");
            for(int r=0;r<4;++r) {
                int l=i+(r>>1),t=j+(r&1),X=2*l,Y=2*t;
                I g=bases[l*row+t]+correction(x,y,X,Y,0)+correction(x,H-y,X,H-Y,B);
                verify(g>=-32*D&&g<=2*D,"large residual");
                a.G[r]=int(g);
            }
        }
    }
    Model(int mesh,int angles,int rate):m(mesh),S(2*angles) {
        lambda=rate;
        H=2*m;
        N=get(1,64);B=get(1,96);K=get(1,96);
        k=K/gcd(K,B*H);
        R=B*H/gcd(K,B*H);
        verify(m%N==0 && Q%H==0 && R<=4096 && k<=4,"resolution not supported");
        I sum=0;
        for(int j=0;j<4;++j){
            int last=(j<2?N:2*N);
            for(int i=0;i<=last;++i){
                int a=get(0,2*D);
                u[j].push_back(a);
                verify(j<2||!a,"nonzero diagonal");
                if(i)sum+=a+u[j][i-1];
            }
        }
        cost=ceiling(sum,N);
        Big panels=0;
        for(int b=0;b<2*B;++b){
            vector<int> a;
            for(int i=0;i<=K;++i)a.push_back(get(0,2*D));
            w.push_back(a);
            for(int i=0;i<K;++i){
                for(int j=0;j<=64;++j){
                    I v=I(64-j)*a[i]+j*a[i+1];
                    panels+=v*sqrt_up(v*8192*8192)*(j&&j!=64?2:1);
                }
            }
        }
        I area=ceiling(panels,Big(B)*K*128*512*8192);
        cost+=upper([=](Big c){return 27*Big(den)*den*D*c*c*rate>=400*Big(num)*num*area*area;});
        build();
    }
    int test(int x0,int x1,int y0,int y1) const {
        int h=Q/H;
        vector<int> heights(2*S);
        for(int i=0;i<m;++i)for(int j=0;j<m;++j){
            int x=(2*i+1)*h,y=(2*j+1)*h;
            const auto &v=field[i*m+j].G;
            // Bound the product of two affine majorants using its
            // quadratic Bernstein coefficients on each of four triangles.
            int distances[5];
            I peak=0;
            for(int r=0;r<5;++r){
                int a=r==4?x:(r&2)?x+h:x-h;
                int b=r==4?y:(r&1)?y+h:y-h;
                distances[r]=max(abs(a-x0),abs(a-x1))+max(abs(b-y0),abs(b-y1));
                peak=max(peak,2*I(v[r])*distances[r]);
                for(int t=0;t<r;++t)if(r==4||(t^r)!=3){
                    peak=max(peak,I(v[t])*distances[r]+I(v[r])*distances[t]);
                }
            }
            int bound=ceiling(peak,2*Q);
            for(int signx:{1,-1})for(int signy:{1,-1}){
                int A=min(signx*(x-x0),signx*(x-x1))-h;
                int C=max(signx*(x-x0),signx*(x-x1))+h;
                int B0=min(signy*(y-y0),signy*(y-y1))-h;
                int E=max(signy*(y-y0),signy*(y-y1))+h;
                if(C<=0||E<=0)continue;
                A=max(A,0);B0=max(B0,0);
                int left=S*A/(A+E),right=(S*C-1)/(C+B0);
                int offset=signx==signy?S:0;
                for(int n=left;n<=right;++n){
                    heights[offset+n]=max(heights[offset+n],bound);
                }
            }
        }
        Big squares=0;
        for(int h:heights)squares+=I(h)*h;
        int terminal=upper([=,this](Big c){return 3*Big(den)*den*S*c*c>=Big(num)*num*squares;});
        return ceiling(Big(50)*(cost+terminal),100-lambda);
    }
};
constexpr int n=Q/2;
static int difference[n+1][n+1];
static void run(const char *path){
    file.open(path);
    int models=get(1,20000),peak=0,boxes=0;
    for(int i=0;i<models;++i){
        int m=get(16,512),s=get(16,16384),count=get(1,10000000);
        verify(boxes+count<=10000000,"too many boxes");
        int l=get(10,50);
        Model t(m,s,l),h(m,s,l);
        verify(t.u[0]==h.u[0]&&t.u[1]==h.u[1],"different coordinate weights");
        t.cost+=h.cost;
        for(size_t j=0;j<t.field.size();++j)for(int r=0;r<5;++r){
            int d=h.field[j].G[r];
            t.field[j].G[r]=max(0,t.field[j].G[r]+2*max(0,d));
        }
        for(int j=0;j<count;++j){
            int x=get(0,n-1),X=get(x+1,n),y=get(0,n-1),Y=get(y+1,n);
            int c=t.test(x,X,y,Y);
            peak=max(peak,c);
            verify(c<goal,"mass 1.84 not excluded");
            ++boxes;
            ++difference[x][y];--difference[x][Y];
            --difference[X][y];++difference[X][Y];
        }
        if(i%10==0)cout<<"block "<<i+1<<" boxes "<<boxes<<" maximum "<<peak<<endl;
    }
    string spare;
    verify(!(file>>spare)&&file.eof(),"bad end of file");
    for(int x=0;x<n;++x)for(int y=0;y<n;++y){
        int &a=difference[x][y];
        if(x)a+=difference[x-1][y];
        if(y)a+=difference[x][y-1];
        if(x&&y)a-=difference[x-1][y-1];
        if(y<=x)verify(a>0,"gap in terminal square");
    }
    cout<<"PASSED  "<<models<<" models, "<<boxes<<" boxes, maximum "<<peak<<"/"<<D<<endl;
}
}
int main(int argc,char**argv){
    if(argc!=2)return 2;
    replay::run(argv[1]);
}

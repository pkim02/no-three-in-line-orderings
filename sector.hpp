#include "bounds.hpp"
namespace certificate {
constexpr int resolution=4096;
inline int Dual::envelope(const Box &Q,int S,vector<int> &z) const {
    require(S>=16&&S<=16384,"bad angles");
    require(resolution%M==0,"incompatible resolutions");
    require(0<=Q.x0&&Q.x0<=Q.x1&&Q.x1<=resolution&&0<=Q.y0&&Q.y0<=Q.y1&&Q.y1<=resolution,"invalid rectangle");
    int h0=resolution/M;
    z.assign(2*S,0);
    for(int y=0;y<m;++y)for(int x=0;x<m;++x) {
        const auto &t=data[y*m+x];
        int X=(2*x+1)*h0,Y=(2*y+1)*h0;
        z64 h[5],a=0;
        for(int j=0;j<5;++j) {
            int u=X+xs[j]*h0,v=Y+ys[j]*h0;
            h[j]=z64(t.g[j])*(max(u-Q.x0,Q.x1-u)+max(v-Q.y0,Q.y1-v));
        }
        for(int j=0;j<4;++j){
            int b=(j+1)%4;
            int hi=max({t.g[j],t.g[b],t.g[4]}),lo=min({t.g[j],t.g[b],t.g[4]});
            a=max(a,2*max({h[j],h[b],h[4]})+z64(h0)*(hi-lo));
        }
        int val=int(up(a,2*resolution));
        for(int i=0;i<2;++i)for(int j=0;j<2;++j){
            int x0=max(0,i?Q.x0-X-h0:X-h0-Q.x1);
            int x1=i?Q.x1-X+h0:X+h0-Q.x0;
            int y0=max(0,j?Q.y0-Y-h0:Y-h0-Q.y1);
            int y1=j?Q.y1-Y+h0:Y+h0-Q.y0;
            if(x1<=0||y1<=0)continue;
            int first=S*x0/(x0+y1),last=(S*x1+x1+y0-1)/(x1+y0);
            int *p=z.data()+(i^j)*S;
            for(int l=first;l<last;++l)p[l]=max(p[l],val);
        }
    }
    z128 t=0;
    for(auto v:z)t+=z64(v)*v;
    return penalty(pi_a*pi_a*t,3*pi_b*pi_b*S,false);
}
}

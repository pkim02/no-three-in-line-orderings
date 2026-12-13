#include "sector.hpp"
using namespace certificate;
static constexpr int half=resolution/2;
static bool covered[half][half];
int main(int argc,char **argv) {
    try {
        require(argc==2,"usage: check certificate.txt");
        std::ifstream in(argv[1]);
        int models=read(in,1,20000);
        int total=0,maximum=0;
        for(int i=0;i<models;++i){
            int m=read(in,16,512),s=read(in,16,16384);
            int count=read(in,1,10000000);
            require(total+count<=10000000,"too many boxes");
            Dual f(in,m);
            for(int j=0;j<count;++j){
                int x=read(in,0,half-1),xx=read(in,x+1,half);
                int y=read(in,0,half-1),yy=read(in,y+1,half);
                Box q={x,xx,y,yy};
                int value=f.bound(q,s);
                if(value>=target) {
                    std::cerr<<"block "<<i<<" box "<<j<<" upper bound "<<value<<"/"<<unit<<"\n";
                    throw std::runtime_error("target not met");
                }
                maximum=max(maximum,value);
                ++total;
                for(int a=x;a<xx;++a)for(int b=y;b<yy;++b)covered[a][b]=true;
            }
        }
        std::string junk;
        require(!(in>>junk)&&in.eof(),"trailing data or read error");
        for(int x=0;x<half;++x)for(int y=0;y<=x;++y)
            require(covered[x][y],"uncovered terminal cell");
        std::cout<<"PASS  blocks "<<models<<"  rectangles "<<total
                 <<"  upper bound "<<maximum<<"/"<<unit<<"\n";
        return 0;
    } catch (std::exception &e){
        std::cerr<<"FAIL  "<<e.what()<<"\n";
        return 1;
    }
}

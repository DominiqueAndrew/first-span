// Extract actual saved meshes with vc_reader's tifxyz API. One CT sample per position.
// This documentation path receives no labels. The input is the unmodified intensity cube.
#define PHYSICAL_CORE_ONLY
#include "through.cpp"
static std::vector<uint8_t> raw(256*256*256);
static int intensity(const V& p) {
    if (!point(p)) return -1;
    for (int k=0;k<3;k++) if (!(p[k]>=0 && p[k]<=255)) return -1;
    int x=int(p[0]),y=int(p[1]),z=int(p[2]);
    const double fx=p[0]-x, fy=p[1]-y, fz=p[2]-z;
    double s=0;
    for(int k=0;k<8;k++) {
        int a=std::min(255,x+(k&1)),b=std::min(255,y+((k>>1)&1)),c=std::min(255,z+(k>>2));
        s+=raw[(c*256+b)*256+a]*(k&1?fx:1-fx)*(k&2?fy:1-fy)*(k&4?fz:1-fz);
    }
    return std::clamp(int(std::lround(s)),0,255);
}
static J meshInfo(const std::string& dir, int step) {
    auto src=load_quad_from_tifxyz(dir);
    auto standard=src->pointSurface();
    Grid grid=load(dir);
    J dst={{"rows",grid.rows},{"cols",grid.cols},{"pitch",step}};
    auto& arr=dst["xyz"]=J::array();
    auto& tex=dst["texture"]=J::array();
    int ok=0, center=0;
    for(int y=0;y<grid.rows;y++)for(int x=0;x<grid.cols;x++){
        auto p=grid(y,x);
        if(point(p)){arr.push_back({p[0],p[1],p[2]});ok++;}
        else arr.push_back(nullptr);
    }
    if(!ok)return dst;
    int h=(grid.rows-1)*step+1,w=(grid.cols-1)*step+1;
    if(w<1||h<1||w>2048||h>2048)throw std::runtime_error("size");
    for(int y=0;y<h;y++)for(int x=0;x<w;x++){
        const float xy[]{float(x)/step,float(y)/step};
        V p;standard->pointsAt(xy,1,p.val,nullptr);
        int a=intensity(p);tex.push_back(a);
        center+=a>=0;
    }
    dst["h"]=h;dst["w"]=w;dst["vertices"]=ok;dst["sampled"]=center;
    return dst;
}
int main(int argc,char**argv) try{
    if(argc!=3||!std::cin.read(reinterpret_cast<char*>(raw.data()),raw.size())||std::cin.peek()!=EOF)
        throw std::runtime_error("atlas INDEX OUTPUT < RAW");
    auto index=J::parse(std::ifstream(argv[1]));
    J output=J::object();
    for(auto&[key,item]:index.items()){
        if(item.is_null()){output[key]=nullptr;continue;}
        auto s=meshInfo(item.at("path"),item.at("step"));
        std::cout<<key<<" | "<<s.at("xyz").size()<<" grid points | "<<s.at("texture").size()<<" samples\n";
        output[key]=std::move(s);
    }
    std::ofstream file(argv[2]);
    file<<output.dump();
    if(!file)throw std::runtime_error("write");
    return 0;
}catch(std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}

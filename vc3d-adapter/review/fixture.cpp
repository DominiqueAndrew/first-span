// Standalone, private evaluation harness. Only a binary semantic cube enters this program.
// Construct connected height patches on the six principal normals. The small source mesh is
// traced at spacing two, smoothed there, then independently decimated for each casting scale.
#include <vc_reader/tifxyz.hpp>
#include <vc_reader/zarr_write.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <deque>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <span>
#include <stdexcept>
#include <vector>
namespace fs = std::filesystem;
using json = nlohmann::json;
using Mask = std::vector<uint8_t>;
using V = std::array<float, 3>;
static constexpr int N = 256, R = 30, L = 2*R+1;
static constexpr int dr[] = {-1,0,1,0}, dc[] = {0,1,0,-1};
static int offset(int r,int c) {return r*L+c;}
static V world(int axis,float a,float b,float d) {
    V p{};
    p[axis]=d; p[(axis+1)%3]=a; p[(axis+2)%3]=b;
    return p;
}
static bool inside(const Mask& v,int axis,int a,int b,int d) {
    const auto p = world(axis,a,b,d);
    return v[(int(p[2])*N+int(p[1]))*N+int(p[0])]!=0;
}
static std::vector<float> mids(const Mask& v,int axis,int a,int b) {
    std::vector<float> m;
    int begin=-1;
    for(int s=32;s<224;++s) {
        if(inside(v,axis,a,b,s)) {
            if(begin<0)begin=s;
        } else if(begin>=0) {
            const int width=s-begin;
            const float d=(s+begin-1)*0.5f;
            if(width>=2 && width<=16 && d>=54 && d<=201)m.push_back(d);
            begin=-1;
        }
    }
    return m;
}
struct Patch {
    int axis,a,b;
    float shell;
    std::vector<float> h;
    int filled=0;
    double rough=0;
    V point(int r,int c) const {
        const float t=h[offset(r,c)];
        if(t<0)return {-1,-1,-1};
        return world(axis,a+2*(c-R),b+2*(r-R),t);
    }
};
static Patch trace(int axis,int a,int b,float mid,const std::vector<std::vector<float>>& candidates) {
    Patch p{axis,a,b,mid,std::vector<float>(L*L,-1)};
    std::deque<std::pair<int,int>> q{{R,R}};
    p.h[offset(R,R)]=mid;
    while(!q.empty()) {
        const auto [r,c]=q.front();
        q.pop_front(); ++p.filled;
        for(int k=0;k<4;++k) {
            const int rr=r+dr[k],cc=c+dc[k];
            if(rr<0||cc<0||rr>=L||cc>=L||p.h[offset(rr,cc)]>=0)continue;
            float best=4.01f,value=-1;
            for(float v:candidates[offset(rr,cc)]) {
                const float d=std::abs(v-p.h[offset(r,c)]);
                if(d<best){best=d;value=v;}
            }
            if(value>=0) {
                p.h[offset(rr,cc)]=value;
                q.emplace_back(rr,cc);
            }
        }
    }
    // Normalized convolution over the traced component. Keep holes as holes.
    for(int pass=0;pass<3;++pass) {
        auto out=p.h;
        for(int r=0;r<L;++r) for(int c=0;c<L;++c) {
            const float t=p.h[offset(r,c)];
            if(t<0)continue;
            float sum=0,weight=0;
            for(int rr=std::max(0,r-1);rr<=std::min(L-1,r+1);++rr)
                for(int cc=std::max(0,c-1);cc<=std::min(L-1,c+1);++cc) {
                    const float v=p.h[offset(rr,cc)];
                    if(v<0)continue;
                    if(pass==0)p.rough+=std::min(10.0f,std::abs(v-t));
                    if(std::abs(v-t)>6)continue;
                    const float w=(rr==r?2:1)*(cc==c?2:1);
                    weight+=w;sum+=w*v;
                }
            out[offset(r,c)]=sum/weight;
        }
        p.h.swap(out);
    }
    p.rough/=std::max(1,p.filled);
    return p;
}
static bool redundant(const Patch& a,const Patch& b) {
    // Reduce repeat coverage of the same sheet across nearby starting points.
    const auto p=a.point(R,R);
    for(int r=0;r<L;r+=2) for(int c=0;c<L;c+=2) {
        const auto t=b.point(r,c);
        float d=0;
        for(int k=0;k<3;++k)d+=(p[k]-t[k])*(p[k]-t[k]);
        if(d<11*11)return true;
    }
    return false;
}
static auto patches(const Mask& v) {
    std::vector<Patch> choices, chosen;
    for(int axis=0;axis<3;++axis)for(auto [a,b]:{std::pair{128,128},{116,140},{140,116}}) {
        std::vector<std::vector<float>> candidates(L*L);
        for(int r=0;r<L;++r)for(int c=0;c<L;++c)
            candidates[offset(r,c)]=mids(v,axis,a+2*(c-R),b+2*(r-R));
        for(float d:candidates[offset(R,R)]) {
            auto p=trace(axis,a,b,d,candidates);
            if(p.filled*10>=L*L*6)choices.emplace_back(std::move(p));
        }
    }
    std::stable_sort(choices.begin(),choices.end(),[](const auto& a,const auto& b) {
        return a.filled-35*a.rough>b.filled-35*b.rough;
    });
    for(auto& p:choices) {
        if(std::any_of(chosen.begin(),chosen.end(),[&](const auto& b){return redundant(p,b)||redundant(b,p);}))continue;
        chosen.emplace_back(std::move(p));
        if(chosen.size()==4)break;
    }
    return chosen;
}
static json exportPatch(const fs::path& dir,const Patch& p,int index,int stride) {
    int h=60/stride,n=2*h+1;
    std::vector<float> xyz;
    int valid=0;
    for(int r=-h;r<=h;++r)for(int c=-h;c<=h;++c) {
        auto t=p.point(R+r*stride/2,R+c*stride/2);
        xyz.insert(xyz.end(),t.begin(),t.end());
        valid+=t[0]>=0;
    }
    const auto name="s"+std::to_string(index)+"_step"+std::to_string(stride);
    vcr::tifxyz::Metadata meta;
    meta.uuid=name;meta.scale={1./stride,1./stride};
    meta.extra={{"source","connected semantic run midpoints only"},{"vc_gsfs_params",{{"step_size",stride}}}};
    vcr::tifxyz::Surface surface(n,n,std::move(xyz),{},std::move(meta));
    vcr::tifxyz::write(dir/name,surface);
    auto check=vcr::tifxyz::read((dir/name).string());
    if(check.xyz()!=surface.xyz() || check.valid()!=surface.valid()) throw std::runtime_error("source grid roundtrip");
    return json{{"name",name},{"axis",p.axis},{"center",p.point(R,R)},{"side",n},{"step",stride},
                {"fine_valid",p.filled},{"fine_total",L*L},{"roughness",p.rough},{"stored_valid",valid}};
}
int main(int argc,char** argv) try {
    if(argc!=3)throw std::runtime_error("fixture OUTPUT ENCODING(1 or 255)");
    const fs::path out=argv[1];
    const int high=std::stoi(argv[2]);
    if(high!=1 && high!=255)throw std::runtime_error("encoding");
    Mask mask(N*N*N);
    if(!std::cin.read(reinterpret_cast<char*>(mask.data()),mask.size())||std::cin.peek()!=EOF)
        throw std::runtime_error("expected a 256-cube of uint8");
    const auto n=std::count(mask.begin(),mask.end(),uint8_t{1});
    if(*std::max_element(mask.begin(),mask.end())>1)throw std::runtime_error("nonbinary semantic crop");
    if(!fs::create_directories(out))throw std::runtime_error("new output required");
    json receipt={{"material",n},{"level",high},{"patches",json::array()}};
    if(high==1) {
        auto pp=patches(mask);
        for(int i=0;i<int(pp.size());++i)
            for(int stride:{4,10,20})receipt["patches"].push_back(exportPatch(out,pp[i],i,stride));
    }
    if(high==255)for(auto& v:mask)v*=255;
    vcr::zarr::CreateOptions opts;
    opts.shape={N,N,N};opts.chunks={64,64,64};opts.compressor="zstd";opts.level=2;
    auto dst=vcr::zarr::Writer::create(out/"volume"/"0",opts);
    dst.writeRegion({0,0,0},opts.shape,mask.data());
    std::ofstream(out/"volume"/".zgroup")<<R"({"zarr_format":2})";
    std::ofstream(out/"volume"/"meta.json")<<json{{"type","vol"},{"uuid","binary"},{"name","Scroll 1 local instance crop"},
        {"width",N},{"height",N},{"slices",N},{"voxelsize",7.91},{"min",0},{"max",high},{"format","zarr"}}.dump(2);
    std::ofstream(out/"fixture.json")<<receipt.dump(2);
    std::cout<<receipt["patches"].size()<<" surfaces, "<<n<<" material voxels\n";
    return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<"\n";return 1;}

// Surface evaluator independent of all projection logic. Input CSV-like JSON lists
// actual tifxyz directories. Human IDs are supplied only to this program on stdin.
#include <vc/core/util/QuadSurface.hpp>
#include <vc_reader/tifxyz.hpp>
#include <opencv2/core.hpp>
#include <nlohmann/json.hpp>
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
using V=cv::Vec3f;
using J=nlohmann::json;
using Grid=cv::Mat_<V>;
static std::vector<uint16_t> truth(256*256*256);
static bool point(const V& p) {
    return vcr::tifxyz::vertexValid(p.val);
}
static int label(const V& p) {
    if(!point(p))return 0;
    int x=int(std::nearbyint(p[0])),y=int(std::nearbyint(p[1])),z=int(std::nearbyint(p[2]));
    if(x<0||y<0||z<0||x>=256||y>=256||z>=256)return 0;
    return truth[(z*256+y)*256+x];
}
static int id(const V& p,const V& n) {
    int a=0;
    for(int k=-1;k<=1;++k) {
        const int b=label(p+n*float(k));
        if(b && a && a!=b)return -1;
        if(b)a=b;
    }
    return a;
}
struct Ref {
    V p{-1,-1,-1},n{};
    int own=0,target=0,first=-1,last=-1;
    bool eligible()const{return own>0&&target>0;}
};
static Ref reference(const V& p,V n) {
    Ref a;
    if(!point(p)||!std::isfinite(cv::norm(n))||cv::norm(n)<=1e-6)return a;
    for(auto d:p.val)if(d<53||d>202)return a;
    a.p=p;a.n=n;
    a.own=id(p,n);
    if(a.own<=0)return a;
    int prev=0;
    for(int k=1;k<=52;++k) {
        int q=label(p+n*float(k));
        if(a.target>0) {
            if(q!=a.target)break;
            a.last=k;
        } else if(q>0&&q!=a.own&&prev==q) {
            a.target=q;a.first=k-1;a.last=k;
        }
        prev=q;
    }
    return a;
}
static bool oriented(const V& a,const V& b,const V& c,const V& x,const V& y,const V& z) {
    const auto src=(b-a).cross(c-a), dst=(y-x).cross(z-x);
    return src.dot(dst)>0;
}
static double area(const V& x,const V& y,const V& z) {
    return 0.5*cv::norm((y-x).cross(z-x));
}
struct Eval {
    int n=0, own=0, eligible=0, hit=0, exact=0, same=0, other=0, air=0, multi=0, missing=0;
    int faces=0,ok=0,inverted=0,holes=0,off=0,middle=0,near=0,near_ok=0,against=0,shift=0;
    int first_hit=0, valid=0,veryfar=0, close=0,tight=0,tight_ok=0;
    double face_area=0,good_area=0,center_error=0,slant=0;
    int largest=0;
    J json()const {
       return {{"source",n},{"known_source",own},{"eligible",eligible},{"correct",hit},{"exact",exact},
          {"same",same},{"other",other},{"air",air},{"multi",multi},{"missing",missing},{"raw_valid",valid},
          {"faces",faces},{"correct_faces",ok},{"reversed_faces",inverted},{"gap_faces",holes},{"wrong_faces",off},
          {"largest",largest},{"eligible_origin_area",face_area},{"correct_origin_area",good_area},
          {"sum_abs_center_error",center_error},{"sum_lateral_offset",slant},{"within_2",middle},
          {"adjacent_short",near},{"correct_short",near_ok},{"opposite",against},{"displaced",shift},
          {"correct_first_crossing",first_hit},{"outside",veryfar},{"source_2",close},
          {"strict_eligible",tight},{"strict_correct",tight_ok}};
    }
};
static Grid load(const std::string& name) {
    auto file=vcr::tifxyz::read(name);
    Grid out(int(file.rows()),int(file.cols()));
    for(int i=0;i<out.rows*out.cols;++i)
        out(i/out.cols,i%out.cols)=file.valid()[i]?V(file.xyz().data()+3*i):V(-1,-1,-1);
    return out;
}
static Grid regrid(const Grid& mesh,int rows,int cols,double scale) {
    if(scale==1.&&mesh.size()==cv::Size(cols,rows))return mesh;
    if(!(scale>0))throw std::runtime_error("invalid scale");
    Grid out(rows,cols,V(-1,-1,-1));
    QuadSurface target(mesh,{1,1});
    auto surface=target.pointSurface();
    for(int r=0;r<rows;++r)for(int c=0;c<cols;++c) {
        const float xy[]{std::clamp(float((c+0.5)*scale-0.5),0.f,float(mesh.cols-1)),
                         std::clamp(float((r+0.5)*scale-0.5),0.f,float(mesh.rows-1))};
        surface->pointsAt(xy,1,out(r,c).val,nullptr);
    }
    return out;
}
static J grade(const J& spec,const Grid& src,const std::vector<Ref>& refs,const Grid& dest,std::string& map) {
    Eval e;
    int h=src.rows,w=src.cols;
    std::vector<int> pass(h*w),good(h*w);
    map.assign(h*w,'-');
    for(int r=0;r<h;++r)for(int c=0;c<w;++c) {
        int i=r*w+c;
        const auto& t=refs[i];
        const auto& d=dest(r,c);
        e.n+=point(src(r,c));e.own+=t.own>0;e.valid+=point(d);
        if(!t.eligible())continue;
        ++e.eligible;
        const bool near=(t.first+t.last)<=29;
        e.near+=near;
        const bool strict=label(t.p)==t.own && t.first>=4 && t.last<52 && t.last-t.first>=2;
        e.tight+=strict;
        if(!point(d)){++e.missing;map[i]='_';continue;}
        const float z=(d-t.p).dot(t.n);
        const int a=id(d,t.n);
        e.veryfar+=z>52||z<=0;
        e.close+=z<=2.0f;
        e.against+=id(t.p-t.n*z,t.n)==t.target;
        e.shift+=id(t.p+t.n*(z+12.f),t.n)==t.target;
        const float error=std::abs(z-(t.first+t.last)*0.5f);
        e.center_error+=error;
        e.slant+=cv::norm((d-t.p)-t.n*z);
        e.middle+=error<=2.0;
        if(a==t.target) {
            pass[i]=1;++e.hit;e.near_ok+=near;e.tight_ok+=strict;
            const bool exact=label(d)==a;
            e.exact+=exact;
            if(z>=t.first-1.5&&z<=t.last+1.5)++e.first_hit;
            map[i]=exact?'G':'g';
        } else if(a==t.own){++e.same;map[i]='S';}
        else if(a>0){++e.other;map[i]='X';}
        else if(a==0){++e.air;map[i]='.';}
        else{++e.multi;map[i]='?';}
    }
    for(int r=0;r<h-1;++r)for(int c=0;c<w-1;++c) {
        int i=r*w+c;
        const int corners[4]={i,i+1,i+w,i+w+1};
        auto all=[&](auto cond){return std::all_of(corners,corners+4,cond);};
        if(!refs[i].eligible()||!all([&](int j){return refs[j].target==refs[i].target && refs[j].own==refs[i].own;}))continue;
        ++e.faces;
        auto a=src(r,c),b=src(r,c+1),d=src(r+1,c),f=src(r+1,c+1);
        const double A=area(a,b,d)+area(f,d,b);
        e.face_area+=A;
        if(!all([&](int j){return point(dest(j/w,j%w));})){++e.holes;continue;}
        auto x=dest(r,c),y=dest(r,c+1),u=dest(r+1,c),v=dest(r+1,c+1);
        if(!oriented(a,b,d,x,y,u)||!oriented(f,d,b,v,u,y)){++e.inverted;continue;}
        if(!all([&](int j){return pass[j];})){++e.off;continue;}
        good[i]=1;e.good_area+=A;++e.ok;
    }
    // Largest edge-connected component of correct faces on a common pair of sheet IDs.
    for(int i=0;i<h*w;++i)if(good[i]) {
        std::vector<int> stack{i};good[i]=0;int k=0;
        while(!stack.empty()) {
            int j=stack.back();stack.pop_back();++k;
            for(int p:{j-1,j+1,j+w,j-w})
              if(p>=0&&p<h*w&&good[p]&&std::abs(p/w-j/w)+std::abs(p%w-j%w)==1
                 &&refs[p].target==refs[j].target&&refs[p].own==refs[j].own) {
                good[p]=0;stack.push_back(p);
              }
        }
        e.largest=std::max(k,e.largest);
    }
    if(e.hit+e.same+e.other+e.air+e.multi+e.missing!=e.eligible ||
       e.ok+e.off+e.holes+e.inverted!=e.faces)throw std::runtime_error("accounting");
    return e.json();
}
int main(int argc,char**argv)try{
    if(argc!=3)throw std::runtime_error("grade CASES.json OUT.json");
    auto jobs=J::parse(std::ifstream(argv[1]));
    if(!std::cin.read(reinterpret_cast<char*>(truth.data()),truth.size()*2)||std::cin.peek()!=EOF)
        throw std::runtime_error("bad instance shape");
    J rec=J::array();
    for(const auto& j:jobs) {
        auto original=load_quad_from_tifxyz(j.at("source").get<std::string>());
        const auto src=original->rawPoints();
        auto surface=original->pointSurface();
        int sign=j.at("sign")=="out"?1:-1;
        std::vector<Ref> refs;
        for(int r=0;r<src.rows;++r)for(int c=0;c<src.cols;++c) {
            V n;const float xy[]{float(c),float(r)};
            surface->pointsAt(xy,1,nullptr,n.val);
            float length=cv::norm(n);
            if(sign==-1)n*=-1.f;
            if(length>1e-6f&&std::isfinite(length))n*=1.f/length;
            refs.push_back(reference(src(r,c),n));
        }
        J row={{"cube",j.at("cube")},{"name",j.at("name")},{"sign",j.at("sign")},{"step",j.at("step")},
               {"shape",{src.rows,src.cols}}};
        for(const auto& [arm,path]:j.at("outputs").items()){
            auto raw=path.is_null()?Grid(src.rows,src.cols,V(-1,-1,-1)):load(path.get<std::string>());
            double scale=j.at("scales").at(arm);
            if(std::lround(src.rows*scale)!=raw.rows||std::lround(src.cols*scale)!=raw.cols)
                throw std::runtime_error("geometry needs explicit registration for "+path.get<std::string>());
            auto dest=regrid(raw,src.rows,src.cols,scale);
            std::string map;
            row["scores"][arm]=grade(j,src,refs,dest,map);row["maps"][arm]=map;
        }
        rec.push_back(row);
    }
    std::ofstream(argv[2])<<rec.dump();
    return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}

// SPDX-License-Identifier: MIT
// Neighbor projection on a single connected tifxyz grid. All distances are in voxels.
#include "NeighborFirstSpan.hpp"
#include <opencv2/imgcodecs.hpp>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>

namespace {
using namespace vc::first_span;
using V = cv::Vec3f;
using Index = cv::Point;
namespace fs = std::filesystem;
const V absent{-1,-1,-1};

bool present(V p) {
    return p != absent && std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]);
}
bool usable(V p) {
    return present(p) && p[0] != -1 && p[1] != -1 && p[2] > 0;
}
void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// Partial derivatives of a height-independent parametric surface. Use a
// one-sided difference at boundaries. A hole cannot supply a tangent.
struct Chart {
    Points grid, dx, dy, mixed;
    bool has(Index i) const {
        return i.inside({0,0,grid.cols,grid.rows}) && present(grid(i));
    }
    std::pair<V,bool> slope(const Points& f, Index i, Index axis) const {
        auto a = has(i-axis) ? i-axis : i;
        auto b = has(i+axis) ? i+axis : i;
        if (a == b) return {{},false};
        return {(f(b)-f(a)) * ((a==i || b==i) ? 1.f : .5f),true};
    }
    explicit Chart(Points p): grid(p), dx(p.size(), V{}), dy(p.size(), V{}), mixed(p.size(), V{}) {
        for (auto it=grid.begin(); it!=grid.end(); ++it) if (present(*it)) {
            auto i=it.pos();
            dx(i)=slope(grid,i,{1,0}).first;
            dy(i)=slope(grid,i,{0,1}).first;
        }
        for (auto it=grid.begin(); it!=grid.end(); ++it) if (present(*it)) {
            auto i=it.pos();
            auto [a,h]=slope(dx,i,{0,1});
            auto [b,w]=slope(dy,i,{1,0});
            if (h || w) mixed(i)=(a+b)*(h && w ? .5f : 1.f);
            // A complete 3 x 3 neighborhood permits the direct central stencil.
            if (h && w) {
                bool full=true;
                for (int y=-1;y<=1;++y) for (int x=-1;x<=1;++x)
                    full &= has(i+Index(x,y));
                const Index se{1,1},sw{-1,1};
                if (full) mixed(i)=(grid(i+se)-grid(i+sw)-grid(i-sw)+grid(i-se))*.25f;
            }
        }
    }
    bool cell(int x,int y) const {
        return has({x,y}) && has({x+1,y}) && has({x,y+1}) && has({x+1,y+1});
    }
    // Tensor product of two cubic Hermite curves. Endpoints are grid samples.
    static V curve(float t,V start,V end,V s0,V s1) {
        float q=t*t, r=q*t;
        float w=3*q-2*r;
        return start*(1-w)+s0*(r-2*q+t)+end*w+s1*(r-q);
    }
    Points sample(cv::Size shape) const {
        Points result(shape,absent);
        for (auto it=result.begin();it!=result.end();++it) {
            auto i=it.pos();
            float u=float(i.x)*(grid.cols-1)/(shape.width-1);
            float v=float(i.y)*(grid.rows-1)/(shape.height-1);
            int x=std::min(int(u),grid.cols-2), y=std::min(int(v),grid.rows-2);
            if (!cell(x,y)) continue;
            auto row=[&](int j,const Points& a,const Points& b) {
                return curve(u-x,a(j,x),a(j,x+1),b(j,x),b(j,x+1));
            };
            V p=curve(v-y,row(y,grid,dx),row(y+1,grid,dx),row(y,dy,mixed),row(y+1,dy,mixed));
            if (usable(p)) *it=p;
        }
        return result;
    }
    V unit(Index i,bool inward) const {
        if (!usable(grid(i)) || !cell(std::min(i.x,grid.cols-2),std::min(i.y,grid.rows-2))) return {};
        V v=dx(i).cross(dy(i));
        float m=std::max({std::abs(v[0]),std::abs(v[1]),std::abs(v[2])});
        if (!(m>0)) return {};
        v *= 1.f/m;
        v *= (inward ? -1.f : 1.f)/std::sqrt(v.dot(v));
        return v*(1.f/float(cv::norm(v)));
    }
};

float localDepth(const Spans& spans,Index i) {
    auto box=cv::Rect(i.x-4,i.y-4,9,9) & cv::Rect({},spans.size());
    std::vector<float> depths;
    for (auto s : spans(box)) if (s[0]>0) depths.push_back(midpoint(s));
    if (depths.empty()) return -1;
    std::sort(depths.begin(),depths.end());
    return .5f*(depths[depths.size()/2]+depths[(depths.size()-1)/2]);
}

// Remove any entire quad for which either triangle flips relative to its source.
Points prune(const Points& src,const Points& guess) {
    Points result=guess.clone();
    for (int y=1;y<src.rows;y++) for (int x=1;x<src.cols;x++) {
        cv::Rect box(x-1,y-1,2,2);
        auto q=guess(box);
        if (!std::all_of(q.begin(),q.end(),usable)) continue;
        auto face=[](const Points& g,int k) {
            return (g(1-k,k)-g(k,k)).cross(g(k,1-k)-g(k,k));
        };
        for (int k : {0,1}) {
            auto u=face(src(box),k),v=face(q,k);
            float s=float(cv::norm(u)), t=float(cv::norm(v));
            if (s>1e-6f && (t<=1e-8f || u.dot(v)<-1e-6f*s*t)) result(box).setTo(absent);
        }
    }
    return result;
}

// Interpolate only between two supported sides, never from a previous fill.
std::optional<V> bridge(const Points& measured, Index center,Index axis) {
    V sum[2]{};
    float position[2]{};
    for (int side : {0,1}) {
        int n=0, sign=2*side-1;
        for (int j=1;n<5;++j) {
            auto k=center+axis*(sign*j);
            if (!k.inside({0,0,measured.cols,measured.rows})) break;
            if (!usable(measured(k))) continue;
            sum[side]+=measured(k);
            position[side]+=j;
            ++n;
        }
        if (!n) return {};
        sum[side]*=1.f/n;
        position[side]/=n;
    }
    float t=position[0]/(position[0]+position[1]);
    return sum[0]*(1-t)+sum[1]*t;
}

Points project(const Points& grid,float pitch,bool inward,cv::Vec3i dims,const std::vector<unsigned char>& mask) {
    RaySearch scan{1.,200.,1.,.5,1,4,{dims[2],dims[1],dims[0]}};
    int n=subdivisions(grid.size(),{1/pitch,1/pitch});
    cv::Size size((grid.cols-1)*n+1,(grid.rows-1)*n+1);
    check(size.area()<=4'000'000,"Grid exceeds the supported working size");
    Points src=n==1 ? grid : Chart(grid).sample(size);
    Points dir(size,V{});
    Mask ok(size,0);
    {
        Chart surface(src);
        for (auto it=dir.begin();it!=dir.end();++it) {
            *it=surface.unit(it.pos(),inward);
            ok(it.pos())=cv::norm(*it)>.5;
        }
    }
    stabilizeNormals(dir,ok);
    Spans spans(size,cv::Vec2f{});
    auto value=[&](cv::Vec3d p) {
        return mask[(size_t(p[2])*dims[1]+size_t(p[1]))*dims[0]+size_t(p[0])];
    };
    int hits=0;
    for (auto it=spans.begin();it!=spans.end();++it) {
        auto i=it.pos();
        if (ok(i)) {
            *it=scan.trace(src(i),dir(i),value);
            hits+=(*it)[0]>0;
        }
    }
    cv::Mat_<float> z(size,-1.f);
    for (auto it=z.begin();it!=z.end();++it) if (ok(it.pos())) *it=localDepth(spans,it.pos());
    relax(src,ok,spans,dir,z,float(scan.max_distance),true);
    Points raw(size,absent);
    for (auto it=raw.begin();it!=raw.end();++it) {
        auto i=it.pos();
        V candidate=src(i)+dir(i)*z(i);
        if (z(i)>0 && scan.contains(candidate)) *it=candidate;
    }
    const Points kept=prune(src,raw);
    Points dense=kept.clone();
    for (auto it=dense.begin();it!=dense.end();++it) {
        auto i=it.pos();
        if (usable(*it) || !usable(src(i))) continue;
        auto a=bridge(kept,i,{1,0}),b=bridge(kept,i,{0,1});
        if (!a && !b) continue;
        V p=(a && b) ? (*a+*b)*.5f : (a ? *a : *b);
        if (scan.contains(p) && cv::norm(p-src(i))<=scan.max_distance) *it=p;
    }
    Points out=n==1 ? dense : fitGrid(grid,src,dense,spans,n,scan,usable);
    double scale=areaScale(grid,out,usable);
    std::cerr<<"rays="<<cv::countNonZero(ok)<<" spans="<<hits<<" scale="<<scale<<"\n";
    if (!(scale>0) || !std::isfinite(scale)) return {};
    scale=std::clamp(scale,.5,2.);
    cv::Size target(std::max(2,int(std::round(grid.cols*scale))),std::max(2,int(std::round(grid.rows*scale))));
    if (std::abs(scale-1)>.01 && target!=grid.size()) {
        check(target.area()<=4'000'000,"Output exceeds the supported grid size");
        out=Chart(out).sample(target);
        if (!areaScale(out,out,usable)) return {};
    }
    return out;
}

Points load(const fs::path& path) {
    std::vector<cv::Mat> xyz;
    for (auto f: {"x.tif","y.tif","z.tif"}) {
        auto im=cv::imread((path/f).string(),cv::IMREAD_UNCHANGED);
        check(im.type()==CV_32FC1 && im.rows>=2 && im.cols>=2 && im.total()<=4000000 &&
              (xyz.empty() || im.size()==xyz.front().size()),"Expected matching float32 XYZ TIFFs");
        xyz.push_back(im);
    }
    Points p;
    cv::merge(xyz,p);
    // The tifxyz storage convention excludes any negative coordinate.
    for (V& a:p) if (!present(a) || std::min({a[0],a[1],a[2]})<0) a=absent;
    if (fs::exists(path/"mask.tif")) {
        auto m=cv::imread((path/"mask.tif").string(),cv::IMREAD_UNCHANGED);
        check(m.type()==CV_8UC1 && m.size()==p.size(),"Expected an 8-bit surface mask");
        p.setTo(absent,m==0);
    }
    return p;
}
void save(const fs::path& target,const Points& points) {
    check(fs::create_directory(target),"Choose an unused output directory");
    std::vector<cv::Mat> planes;
    cv::split(points,planes);
    for (int k=0;k<3;++k) {
        auto file=target/(std::string(1,"xyz"[k])+".tif");
        check(cv::imwrite(file.string(),planes[k],{cv::IMWRITE_TIFF_COMPRESSION,1}),"Cannot save coordinates");
    }
}
} // namespace
int main(int argc,char** argv) try {
    check(argc==8,"Use first_span.py to supply the mask and metadata");
    cv::setNumThreads(1);
    cv::Vec3i dims;
    size_t bytes=1;
    for (int i=0;i<3;++i) {
        int d=std::stoi(argv[5+i]);
        check(d>0 && d<=65536 && bytes<=268435456u/d,"Mask must fit in 256 MiB");
        dims[i]=d;
        bytes*=d;
    }
    std::string side=argv[3];
    float pitch=std::stof(argv[4]);
    check(std::isfinite(pitch) && pitch>0 && (side=="in" || side=="out"),"Invalid pitch or side");
    std::vector<unsigned char> mask(bytes);
    check(std::cin.read(reinterpret_cast<char*>(mask.data()),bytes) && std::cin.peek()==EOF,"Mask size mismatch");
    for (auto v:mask) check(v==0 || v==1 || v==255,"Expected a binary mask");
    Points out=project(load(argv[1]),pitch,side=="in",dims,mask);
    if (out.empty()) { std::cerr<<"No supported neighboring surface\n"; return 2; }
    save(argv[2],out);
    return 0;
} catch (const std::exception& e) { std::cerr<<e.what()<<"\n"; return 1; }

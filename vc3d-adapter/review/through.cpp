// A second, physical test. Cross the final triangulated surface in XYZ, never by matching
// indices or by finding the nearest target label to a predicted vertex. Handles crop, pad,
// resize and optimizer displacements. Supply human reference IDs only at evaluation time.
#define main vertex_evaluation_main
#include "grade.cpp"
#undef main
#include <optional>
#include <numeric>
#include <limits>
#include <stdexcept>
#include <sstream>
using D=cv::Vec3d;
struct Sample {
    Ref t;
    D axis;
    double area;
};
struct Cover {
    D low{1e8,1e8,1e8},high{-1e8,-1e8,-1e8};
    void add(D p){
        for(int i=0;i<3;++i){low[i]=std::min(low[i],p[i]);high[i]=std::max(high[i],p[i]);}
    }
    bool meets(const D& p,const D& n)const{
        double lo=0,hi=512;
        for(int i=0;i<3;++i){
            if(std::abs(n[i])<1e-13){
                if(p[i]<low[i]-1e-6||p[i]>high[i]+1e-6)return false;
            }else{
                double a=(low[i]-1e-6-p[i])/n[i],b=(high[i]+1e-6-p[i])/n[i];
                if(a>b)std::swap(a,b);
                lo=std::max(lo,a);hi=std::min(hi,b);
                if(lo>hi)return false;
            }
        }
        return true;
    }
};
struct Contact {
    double d;
    bool forward;
    bool operator<(const Contact& o)const{return d<o.d;}
};
struct Triangle {
    D a,edge1,edge2,normal;
    Triangle(D x,D y,D z):a(x),edge1(y-x),edge2(z-x),normal(edge1.cross(edge2)){}
    void hit(const D& p,const D& n,const D& axis,std::vector<Contact>& out)const{
        D h=n.cross(edge2);
        const double det=edge1.dot(h);
        if(std::abs(det)<1e-10)return;
        D s=p-a;
        const double u=s.dot(h)/det;
        if(u< -1e-8||u>1+1e-8)return;
        D q=s.cross(edge1);
        const double v=n.dot(q)/det;
        if(v< -1e-8||u+v>1+1e-8)return;
        const double t=edge2.dot(q)/det;
        if(t>0&&t<=512)out.push_back({t,normal.dot(axis)>0});
    }
    D center()const{return a+(edge1+edge2)*(1./3);}
};
struct Tree {
    std::vector<Triangle> ts;
    struct Node{Cover bounds;int begin,end,left=-1,right=-1;};
    std::vector<Node> nodes;
    int add(int start,int end) {
        int i=nodes.size();
        Node node{Cover{},start,end};
        for(int j=start;j<end;++j){
            const auto &t=ts[j];node.bounds.add(t.a);node.bounds.add(t.a+t.edge1);node.bounds.add(t.a+t.edge2);
        }
        nodes.push_back(node);
        if(end-start>8) {
            D size=node.bounds.high-node.bounds.low;int axis=size[0]>size[1]?0:1;if(size[2]>size[axis])axis=2;
            int mid=(start+end)/2;
            std::nth_element(ts.begin()+start,ts.begin()+mid,ts.begin()+end,[axis](auto& a,auto& b){
                return a.center()[axis]<b.center()[axis];});
            int l=add(start,mid),r=add(mid,end);
            nodes[i].left=l;nodes[i].right=r;
        }
        return i;
    }
    explicit Tree(const Grid& grid, bool alternate=false){
        auto push=[&](V x,V y,V z){
            if(point(x)&&point(y)&&point(z)&&cv::norm((y-x).cross(z-x))>1e-8)
                ts.emplace_back(D(x),D(y),D(z));
        };
        for(int y=0;y<grid.rows-1;++y)for(int x=0;x<grid.cols-1;++x){
            V a=grid(y,x),b=grid(y,x+1),c=grid(y+1,x),d=grid(y+1,x+1);
            if(!alternate){push(a,b,c);push(d,c,b);}
            else{push(a,b,d);push(a,d,c);}
        }
        add(0,ts.size());
    }
    void find(int i,const D& p,const D& n,const D& axis,std::vector<Contact>& out)const{
        const auto& a=nodes[i];
        if(!a.bounds.meets(p,n))return;
        if(a.left>=0){find(a.left,p,n,axis,out);find(a.right,p,n,axis,out);}
        else for(int j=a.begin;j<a.end;++j)ts[j].hit(p,n,axis,out);
    }
    std::vector<Contact> query(const Sample& probe,bool explicit_scan=false)const{
        std::vector<Contact> out;
        const D p(probe.t.p),n(probe.t.n);
        if(explicit_scan)for(auto& a:ts)a.hit(p,n,probe.axis,out);
        else find(0,p,n,probe.axis,out);
        std::sort(out.begin(),out.end());
        // Two triangles sharing an edge represent one crossing. Mixed orientations at the same
        // crossing are not given credit. Nothing is inferred through missing triangles.
        std::vector<Contact> distinct;
        for(auto& v:out) {
            if(!distinct.empty()&&std::abs(v.d-distinct.back().d)<1e-4)
                distinct.back().forward&=v.forward;
            else distinct.push_back(v);
        }
        return distinct;
    }
};
struct Patch {
    std::array<Sample,4> rays;
    double area=0;
    int row=0,col=0;
};
struct Inventory {int quads=0,inside=0,owned=0,paired=0;double all=0,inner=0;};
static std::vector<Patch> sampleSurface(const std::string& path,int sign,Inventory* inv=nullptr) {
    auto src=load_quad_from_tifxyz(path);
    auto grid=src->rawPoints();
    auto manifold=src->pointSurface();
    std::vector<Patch> patches;
    for(int y=0;y<grid.rows-1;++y)for(int x=0;x<grid.cols-1;++x){
        auto a=grid(y,x),b=grid(y,x+1),c=grid(y+1,x),d=grid(y+1,x+1);
        if(!point(a)||!point(b)||!point(c)||!point(d))continue;
        Patch q;q.row=y;q.col=x;q.area=area(a,b,c)+area(d,c,b);
        if(q.area<1e-8)continue;
        if(inv){++inv->quads;inv->all+=q.area;}
        int k=0,inner=0,owned=0,paired=0;
        for(float v:{.25f,.75f})for(float u:{.25f,.75f}){
            V p,n;const float xy[]{x+u,y+v};
            manifold->pointsAt(xy,1,p.val,n.val);
            double len=cv::norm(n);
            if(!(len>1e-6&&std::isfinite(len)))continue;
            n*=float(sign/len);
            auto ref=reference(p,n);
            if(point(ref.p))++inner;
            if(ref.own>0)++owned;
            if(!ref.eligible())continue;
            ++paired;
            auto tangent=((b-a)*(1-v)+(d-c)*v).cross((c-a)*(1-u)+(d-b)*u);
            if(cv::norm(tangent)<1e-7)continue;
            if(k&&(q.rays[0].t.own!=ref.own||q.rays[0].t.target!=ref.target))continue;
            q.rays[k++]={ref,D(tangent),q.area/4};
        }
        if(k==4)patches.push_back(q);
        if(inv) {
            if(inner==4){++inv->inside;inv->inner+=q.area;}
            if(owned==4)++inv->owned;
            if(paired==4)++inv->paired;
        }
    }
    return patches;
}
static char evaluate(const Sample& p,const std::vector<Contact>& xs,std::map<std::string,double>& a){
    if(xs.empty())return 'M';
    if(xs.size()>1)return 'D';
    if(!xs[0].forward)return 'F';
    const auto& r=p.t;
    auto t=float(xs.front().d);
    const V q=r.p+t*r.n;
    int got=id(q,r.n);
    if(t>52)a["beyond_52"]++;
    if(id(r.p-r.n*t,r.n)==r.target)a["opposite"]++;
    if(id(r.p+r.n*(t+12),r.n)==r.target)a["shift"]++;
    if(got==r.own)return 'S';
    if(got==0)return '.';
    if(got<0)return '?';
    if(got!=r.target)return 'X';
    if(t<r.first-1.5||t>r.last+1.5)return 'R';
    return label(q)==r.target?'G':'g';
}
// The largest connected patch is measured separately per source and direction.
// Never join adjacent cells whose *reference* layer identities differ.
using Key=std::pair<int,int>;
static double largest(std::map<Key,const Patch*> cells){
    double high=0;
    while(!cells.empty()) {
        std::vector<const Patch*> stack{cells.begin()->second};
        cells.erase(cells.begin());
        double sum=0;
        while(!stack.empty()){
            const Patch* a=stack.back();stack.pop_back();sum+=a->area;
            int r=a->row,c=a->col;
            for(auto k:{Key{r-1,c},Key{r+1,c},Key{r,c-1},Key{r,c+1}}){
                const auto it=cells.find(k);
                if(it==cells.end())continue;
                const auto& p=a->rays[0].t;
                const auto& q=it->second->rays[0].t;
                if(p.target==q.target&&p.own==q.own){
                    stack.push_back(it->second);cells.erase(it);
                }
            }
        }
        high=std::max(sum,high);
    }
    return high;
}
static J score(const std::vector<Patch>& patches,const Grid& grid,bool flip,std::string* detail=nullptr) {
    Tree target(grid,flip);
    std::map<std::string,double> s;
    for(auto name:{"area","covered","exact","quarter_area","solid_area","opposite","shift","beyond_52",
                   "eligible","panels","perfect","unambiguous","verified_bvh","wrong","returned","skipped","ambiguous","folds"})s[name]=0;
    for(char symbol:std::string("GgMDXFSR.?"))s[std::string(1,symbol)]=0;
    std::map<Key,const Patch*> clean,eligible;
    for(auto n:{"affected_area","switch_area","with_gap","far","unknown","short","short_ok","long_ok",
                "very_clean","strict_good","strict_total","err_sum","err_n","within2","mixed"})s[n]=0;
    for(const auto& face:patches){
        bool good=true,unsullied=true,wrong=false,gap=false,all_exact=true;
        const Key cell{face.row,face.col};
        if(!eligible.emplace(cell,&face).second)throw std::runtime_error("repeated source cell");
        int owner=0;bool switching=false;
        ++s["panels"];s["area"]+=face.area;
        for(const auto& ray:face.rays){
            auto h=target.query(ray);
            if(s["verified_bvh"]<2 || int(s["eligible"])%379==0) {
                auto other=target.query(ray,true);
                if(h.size()!=other.size())throw std::runtime_error("intersection count mismatch");
                for(size_t i=0;i<h.size();++i)
                    if(std::abs(h[i].d-other[i].d)>1e-6||h[i].forward!=other[i].forward)throw std::runtime_error("intersection mismatch");
                ++s["verified_bvh"];
            }
            char cat=evaluate(ray,h,s);
            if(detail)detail->push_back(cat);
            const bool correct=cat=='G'||cat=='g';
            const auto& t=ray.t;
            if(t.first+t.last<=29){++s["short"];s["short_ok"]+=correct;}
            else s["long_ok"]+=correct;
            const bool strict=t.first>=4&&t.last<52&&t.last-t.first>=2&&label(t.p)==t.own;
            s["strict_good"]+=strict&&correct;s["strict_total"]+=strict;
            all_exact&=strict;
            if(cat=='S'||cat=='X'||cat=='R')wrong=true;
            if(cat=='M')gap=true;
            if(h.size()==1&&h[0].forward) {
                const double dist=h.front().d;
                const double error=std::abs(dist-.5*(t.first+t.last));
                s["err_sum"]+=error;++s["err_n"];s["within2"]+=error<=2&&correct;
                const V at=t.p+t.n*float(dist);
                const int got=id(at,t.n);
                if(dist>52)++s["far"];
                if(at[0]>=256||at[1]>=256||at[2]>=256||!point(at))++s["unknown"];
                if(got>0){if(owner&&owner!=got)switching=true;owner=got;}
            }
            ++s[std::string(1,cat)];++s["eligible"];
            if(cat=='G'||cat=='g'){++s["covered"];s["quarter_area"]+=ray.area;}
            else good=false;
            if(cat=='G')++s["exact"];else unsullied=false;
        }
        if(good){++s["perfect"];s["solid_area"]+=face.area;clean[cell]=&face;}
        if(all_exact&&unsullied)++s["very_clean"];
        if(wrong)s["affected_area"]+=face.area;
        if(gap)s["with_gap"]+=face.area;
        if(switching){s["switch_area"]+=face.area;++s["mixed"];}
        if(unsullied)++s["unambiguous"];
    }
    s["largest_clean"]=largest(clean);s["largest_possible"]=largest(eligible);
    if(s["largest_clean"]>s["solid_area"]+1e-6||s["largest_clean"]>s["largest_possible"]+1e-6)
        throw std::runtime_error("component bounds");
    s["returned"]=s["S"];s["skipped"]=s["X"]+s["R"];s["wrong"]=s["returned"]+s["skipped"];
    s["ambiguous"]=s["?"];s["folds"]=s["F"]+s["D"];
    if(s["eligible"]!=s["panels"]*4 || s["eligible"]!=s["covered"]+s["M"]+s["."]+s["wrong"]+s["ambiguous"]+s["folds"])
        throw std::runtime_error("category accounting");
    return s;
}
static void verify(){
    Grid v(9,9);
    for(int r=0;r<9;++r)for(int c=0;c<9;++c)v(r,c)=V(20+c*5,30+r*4,70);
    Tree plane(v);
    Sample probe;probe.axis=D(0,0,1);probe.t.p={40,46,40};probe.t.n={0,0,1};
    auto test=[&](bool expected,bool reverse=false) {
        auto h=plane.query(probe);
        if(h.size()!=size_t(expected)||(expected&&(std::abs(h[0].d-30)>1e-5||h[0].forward==reverse)))throw std::runtime_error("plane");
    };
    test(true);probe.t.p[0]+=1.8;test(true);probe.axis*=-1;test(true,true);probe.t.n*=-1;test(false);
    probe.t.n*=-1;probe.t.p[0]=72;test(false);
    probe.t.p={42,44,40};probe.axis=D(0,0,1);
    Grid padded(21,16,V(-1,-1,-1));
    v.copyTo(padded(cv::Rect(2,1,9,9)));v.copyTo(padded(cv::Rect(2,11,9,9)));
    for(int y=11;y<20;++y)for(int x=2;x<11;++x)padded(y,x)[2]+=10;
    auto hits=Tree(padded).query(probe);
    if(hits.size()!=2||hits[0].d!=30||hits[1].d!=40)throw std::runtime_error("two surfaces");
    padded(5,6)={-1,-1,-1};
    if(Tree(padded).query(probe).size()!=1)throw std::runtime_error("hole");
    if(!Tree(Grid{}).query(probe).empty())throw std::runtime_error("empty copy");
    std::array<Patch,5> group;
    int i=0;
    std::map<Key,const Patch*> m;
    for(auto coord:{Key{0,0},Key{0,1},Key{1,1},Key{2,2},Key{0,2}}) {
        auto& p=group[i];p.area=10;p.row=coord.first;p.col=coord.second;
        p.rays[0].t.own=8;p.rays[0].t.target=i==4?4:3;m[coord]=&p;++i;
    }
    if(largest(m)!=30)throw std::runtime_error("component joins at a corner or across IDs");
}
#ifndef PHYSICAL_CORE_ONLY
int main(int argc,char**argv)try{
    verify();
    if(argc==1){std::cout<<"analytic checks passed\n";return 0;}
    if(argc!=3)throw std::runtime_error("through INPUT.json OUTPUT.json");
    auto rows=J::parse(std::ifstream(argv[1]));
    if(!std::cin.read(reinterpret_cast<char*>(truth.data()),truth.size()*2)||std::cin.peek()!=EOF)throw std::runtime_error("instance input");
    J results=J::array();
    for(const auto& row:rows){
        Inventory inv;
        auto patches=sampleSurface(row.at("source"),row.at("sign")=="out"?1:-1,&inv);
        J res={{"cube",row.at("cube")},{"sign",row.at("sign")},{"name",row.at("name")},{"step",row.at("step")}};
        res["inventory"]={{"quads",inv.quads},{"area",inv.all},{"inner_quads",inv.inside},{"inner_area",inv.inner},
            {"owner_quads",inv.owned},{"paired_quads",inv.paired},{"eligible",patches.size()}};
        if(!(inv.quads>=inv.inside&&inv.inside>=inv.owned&&inv.owned>=inv.paired&&inv.paired>=int(patches.size())))
            throw std::runtime_error("eligibility accounting");
        for(const auto&[key,path]:row.at("outputs").items()){
            auto grid=path.is_null()?Grid{}:load(path.get<std::string>());
            std::string detail;
            res["scores"][key]=score(patches,grid,false,&detail);
            res["contacts"][key]=detail;
            res["alt"][key]=score(patches,grid,true);
        }
        results.push_back(res);
    }
    std::ofstream(argv[2])<<results.dump();
    return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
#endif

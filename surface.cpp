// Exact enumeration of regular square-and-domino polycubes.
// C++17 with unsigned __int128 (GCC or Clang). See paper for the completeness proof.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
namespace {
constexpr int N=80, H=N/2, V=N*N*N, origin=H*(1+N+N*N);
constexpr int axis[]={1,N,N*N}, dirs[]={1,-1,N,-N,N*N,-N*N};
constexpr int off[]={0,1,N,N+1,N*N,N*N+1,N*N+N,N*N+N+1};
int coord(int p,int d){return p/axis[d]%N;}
int line(int p,int d){return d==0 ? p/N : d==1 ? p%N+p/(N*N)*N : p%(N*N);}

// Cells in the octants of a grid vertex have indices 0,...,7.
// An exposed square is an edge of the octant graph crossing the cut.
// Each such edge joins its two signed coordinate directions in the link.
#ifndef AUDIT
bool admissible(int m){
    if(!m || m==255) return true;
    int adj[6]={}, used=0;
    for(int i=0;i<8;++i) if((m>>i)&1) for(int d=0;d<3;++d){
        if((m>>(i^(1<<d)))&1) continue;
        int a=(d+1)%3,b=(d+2)%3;
        int u=2*a+((i>>a)&1), w=2*b+((i>>b)&1);
        adj[u]|=1<<w; adj[w]|=1<<u; used|=(1<<u)|(1<<w);
    }
    for(int i=0;i<6;++i) if(adj[i] && __builtin_popcount(adj[i])!=2) return false;
    int seen=used&-used;
    for(int k=0;k<5;++k) for(int i=0;i<6;++i) if(seen>>i&1) seen|=adj[i];
    if(seen!=used) return false;
    // Three of the four possible squares with the same oriented normal
    // at this vertex would include a coplanar L.
    for(int d:{1,2,4}){
        int count[2]={};
        for(int i=0;i<8;++i) if((m>>i&1) && !(m>>(i^d)&1)) ++count[bool(i&d)];
        if(count[0]>2 || count[1]>2) return false;
    }
    return true;
}
#else
// Audit by connectivity of each color within the octant graph and the
// absence of checkerboards in its six square faces.
bool admissible(int m){
    for(int k:{m,255^m}){
        if(!k) continue;
        int r=k & -k;
        for(int round=0;round<7;round++) for(int i=0;i<8;i++) if(r>>i&1)
            for(int d:{1,2,4}) r|=k&(1<<(i^d));
        if(r!=k) return false;
    }
    for(int d:{1,2,4}) for(int s:{0,d}){
        int a=d==1?2:1,b=7^a^d;
        int t=(m>>s&1)+(m>>(s^a^b)&1);
        int u=(m>>(s^a)&1)+(m>>(s^b)&1);
        if(abs(t-u)==2) return false;
        int uncovered=0;
        for(int i:{s,s^a,s^b,s^a^b}) uncovered+=(m>>i&1) && !(m>>(i^d)&1);
        if(uncovered>2) return false;
    }
    return true;
}
#endif
struct Rule {int forced=0, choice=0, priority=0;};
Rule rules[65536];
void prepare(){
    bool legal[256]; int count=0;
    for(int m=0;m<256;++m) count+=legal[m]=admissible(m);
    for(int m=1;m<256;m++) if(legal[m]){
        int reached=m&-m;
        for(int pass=0;pass<7;pass++) for(int i=0;i<8;i++) if(reached>>i&1)
            for(int bit:{1,2,4}) reached |= m & (1<<(i^bit));
        if(reached!=m) throw logic_error("disconnected octants");
    }
    if(count!=74) throw logic_error("vertex table");
    for(int a=0;a<256;++a) for(int b=0;b<256;++b) if(!(a&b)){
        int common=255, possible=0, ways=0;
        for(int m=0;m<256;++m) if((m&a)==a && !(m&b) && legal[m]){
            common&=m; possible|=m; ++ways;
        }
        Rule &r=rules[a+256*b];
        r.forced=ways ? (common^a)+256*(255^possible^b) : -1;
        if(!legal[a] && ways){
#ifndef AUDIT
            r.choice=__builtin_ctz(255^a^b);
#else
            r.choice=31-__builtin_clz(255^a^b);
#endif
            r.priority=257-ways;
        }
    }
}

#ifndef AUDIT
// Count blocks of occupied positions separated by declared gaps on a line.
// Positions with unknown status are skipped. Only insertion of a first
// occupied position in a gap, or splitting a block, increases the count.
using Bits=__uint128_t;
struct Line {
    Bits occupied=0, empty=0;
    static int leading(Bits x){ // x != 0
        return x>>64 ? __builtin_clzll(x>>64) : 64+__builtin_clzll(x);
    }
    int insert(Bits bit, int value){
        Bits left=bit-1, lo=occupied&left, hi=occupied&~left, gap=empty&left;
        bool l=lo && (!gap || leading(lo)<leading(gap));
        bool r=hi && !(empty & ((hi&-hi)-1) & ~left);
        if(value==1){occupied|=bit; return !l && !r;}
        empty|=bit; return l && r;
    }
    void erase(Bits bit,int value){(value==1?occupied:empty)^=bit;}
};
#else
// Count blocks of occupied positions separated by declared gaps on a line.
// Positions with unknown status are skipped. Only insertion of a first
// occupied position in a gap, or splitting a block, increases the count.
// For each assigned site, store nearest prior assigned neighbors at insertion.
// Undo in reverse order. Check directly by comparing the exposed transitions.
struct Line {
    int8_t a[N]{};
    int insert(int k,int value){
        int u=-1,v=-1;
        for(int j=k-1;j>=0;--j) if(a[j]){u=a[j];break;}
        for(int j=k+1;j<N;++j) if(a[j]){v=a[j];break;}
        a[k]=value;
        return ((u!=value)+(v!=value)-(u!=v))/2;
    }
    void erase(int k,int){a[k]=0;}
};
#endif
Line lines[3][N*N];
int cell[V],vertex[V], bound=0,limit,shard,shards;
struct Change {int p,delta;};
vector<Change> trail;
vector<int> cubes;
bool assign_cell(int p,int value){
    if(cell[p]) return cell[p]==value;
    cell[p]=value;
    int delta=0;
    for(int d=0;d<3;++d)
#ifndef AUDIT
        delta+=lines[d][line(p,d)].insert(Bits(1)<<coord(p,d),value);
#else
        delta+=lines[d][line(p,d)].insert(coord(p,d),value);
#endif
    bound+=delta;
    trail.push_back({p,delta});
    if(value==1) cubes.push_back(p);
    for(int j=0;j<8;++j) vertex[p-off[j]]+=1<<(j+(value==1?0:8));
    return bound<=limit;
}
void restore(size_t start){
    while(trail.size()>start){
        auto [p,delta]=trail.back(); trail.pop_back();
        int value=cell[p]; cell[p]=0; bound-=delta;
        for(int d=0;d<3;++d)
#ifndef AUDIT
            lines[d][line(p,d)].erase(Bits(1)<<coord(p,d),value);
#else
            lines[d][line(p,d)].erase(coord(p,d),value);
#endif
        if(value==1) cubes.pop_back();
        for(int j=0;j<8;++j) vertex[p-off[j]]-=1<<(j+(value==1?0:8));
    }
}
bool cover(int p,int d){
    // At least one of the three positions p-d,p,p+d must be filled.
    if(cell[p-d]+cell[p]+cell[p+d]>-2) return true;
    return assign_cell(!cell[p]?p:!cell[p-d]?p-d:p+d,1);
}
bool propagate(size_t start){
    while(start<trail.size()){
        int p=trail[start++].p;
        for(int o:off){
            int q=p-o, mask=rules[vertex[q]].forced;
            if(mask<0) return false;
            while(mask){
                int j=__builtin_ctz(mask);
                if(!assign_cell(q+off[j&7],j<8?1:-1)) return false;
                mask&=mask-1;
            }
        }
        if(cell[p]==1){
            for(int d:axis) for(int k=-1;k<=1;++k){
                int b=p+k*d;
                if(cell[b]!=1 || cell[b-d]!=1 || cell[b+d]!=1) continue;
                for(int h:dirs) if(abs(h)!=d && !cover(b+h,d)) return false;
            }
        }else{
            for(int h:dirs) if(cell[p+h]==1) for(int d:axis) if(abs(h)!=d)
                for(int k=-1;k<=1;++k){
                    int b=p+h+k*d;
                    if(cell[b]==1 && cell[b-d]==1 && cell[b+d]==1 && !cover(b-h,d))
                        return false;
                }
        }
    }
    return true;
}
// Prefer incomplete vertex configurations and then uncovered straight triples.
// If none remain, branch on the first undecided face neighbor.
int choose(){
    int p=0,best=0;
    for(int b:cubes) for(int o:off){
        const auto &t=rules[vertex[b-o]];
        if(t.priority>best){best=t.priority; p=b-o+off[t.choice];}
    }
    if(p) return p;
    for(int b:cubes) for(int d:axis) if(cell[b-d]==1 && cell[b+d]==1)
        for(int h:dirs) if(abs(h)!=d){
            int q=b+h;
            if(cell[q]!=1 && cell[q-d]!=1 && cell[q+d]!=1)
                return !cell[q]?q:!cell[q-d]?q-d:!cell[q+d]?q+d:-1;
        }
#ifndef AUDIT
    for(int b:cubes) for(int d:dirs) if(!cell[b+d]) return b+d;
#else
    for(int b:cubes) for(int d:dirs) if(!cell[b-d]) return b-d;
#endif
    return 0;
}
uint64_t nodes=0,cut=0,counts[145]={},answers=0;
void finish(){
    int surface=0,seams=0;
    for(int b:cubes) for(int d:dirs) if(cell[b+d]!=1){
        ++surface;
#ifndef AUDIT
        for(int h:axis) if(abs(d)!=h && cell[b+h]==1 && cell[b+d+h]!=1) ++seams;
#else
        for(int h:axis) if(abs(d)!=h && cell[b-h]==1 && cell[b+d-h]!=1) ++seams;
#endif
    }
    if(surface!=2*bound) throw logic_error("run count");
    ++counts[surface];
    if(surface==3*seams){
        ++answers;
        cout<<"match "<<seams<<" "<<cubes.size();
        for(int q:cubes) cout<<" "<<coord(q,0)-H<<","<<coord(q,1)-H<<","<<coord(q,2)-H;
        cout<<'\n';
    }
}
void search(int depth){
    if(depth==20 && cut++%shards!=unsigned(shard)) return;
    ++nodes;
    int p=choose();
    if(p<0) return;
    if(!p){
        if(depth>=20 || !shard) finish();
        return;
    }
    assert(!cell[p]);
    size_t start=trail.size();
    for(int value:{-1,1}){
        if(assign_cell(p,value) && propagate(start)) search(depth+1);
        restore(start);
    }
}
} // namespace
int main(int argc,char**argv){
    if(argc!=2 && argc!=4) return 2;
    int area=stoi(argv[1]);
    shard=argc==4?stoi(argv[2]):0; shards=argc==4?stoi(argv[3]):1;
    if(shard<0 || shard>=shards || area<6 || area>144 || area%2) return 2;
    limit=area/2; prepare();
    // Only cells following the root in (z,y,x) order are available.
    // Cells outside the padded box are never needed. A connected body
    // spanning k layers has area >= 4k+2, so k <= 35.
    for(int x=-36;x<=36;++x) for(int y=-36;y<=36;++y) for(int z=-36;z<=36;++z){
        int p=origin+x+N*y+N*N*z;
        if(p<origin) assign_cell(p,-1);
    }
    size_t start=trail.size();
    if(assign_cell(origin,1) && propagate(start)) search(0);
    for(int a=6;a<=area;++a) if(counts[a]) cout<<"area "<<a<<" "<<counts[a]<<"\n";
    cout<<"summary "<<area<<" "<<shard<<" "<<shards<<" "<<cut<<" "<<nodes<<" "<<answers<<"\n";
}

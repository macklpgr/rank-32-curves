// Independent rank check by row reduction of the transpose. Each row
// corresponds to one ideal, in the order large first, small in reverse.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iterator>
#include <vector>
using namespace std;
using U=uint32_t;
using W=uint64_t;
using Row=vector<U>;
static void need(bool ok) { if(!ok){fprintf(stderr,"invalid input\n");exit(1);} }
static U get() {U x;need(fread(&x,sizeof(x),1,stdin)==1);return x;}
static void add(Row& x,const Row& y){
    Row t;
    t.reserve(x.size()+y.size());
    set_symmetric_difference(x.begin(),x.end(),y.begin(),y.end(),back_inserter(t));
    x.swap(t);
}
int main(){
    U n=get(), m=get(), s=get(), q=get(), k=get();
    need(s<=m);
    vector<Row> A(n);
    for(auto &r:A){
        U h=get();
        vector<U> t(h);
        for(auto &v:t){v=get();need(v<m);}
        sort(t.begin(),t.end());
        for(auto v:t){
            if(!r.empty() && r.back()==v) r.pop_back();
            else r.push_back(v);
        }
    }
    for(U i=0;i<q;i++){
        U a=get(), b=get();need(a<n && b<n);
        add(A[a],A[b]);
    }
    Row piv(k), cnt(m);
    for(auto &j:piv){
        j=get();need(j<n);
        for(auto a:A[j])cnt[a]++;
    }
    need(getchar()==EOF);
    // Keep EVERY small prime, even if absent. Unused large columns vanish.
    Row pos(m),id;
    for(U i=m;i-->0;)if(i<s || cnt[i]){pos[i]=id.size();id.push_back(i);}
    U N=id.size(), L=N-s, M=(k+63)/64;
    fprintf(stderr,"matrix %u labels (%u large), %u equations\n",N,L,k);
    vector<W> mat((size_t)M*N);
    for(U j=0;j<k;j++)for(auto a:A[piv[j]])
        mat[(size_t)(j/64)*N+pos[a]] |= W(1)<<(j%64);
    vector<Row>().swap(A);
    Row active(N);
    for(U i=0;i<N;i++)active[i]=i;
    vector<W> mask(N);
    U large=0,rank=0;
    for(U t=0;t<M && !active.empty();t++){
        W val[64]={},comb[64]={};
        U src[64], d=0, left=0;
        for(U i:active){
            W z=mat[(size_t)t*N+i], a=0;
            while(z){
                int bit=__builtin_ctzll(z);
                if(!val[bit]){
                    val[bit]=z;
                    comb[bit]=a^(W(1)<<d);
                    src[d++]=i;
                    ++rank;
                    large+=(i<L);
                    break;
                }
                z^=val[bit];a^=comb[bit];
            }
            if(!z){mask[i]=a;active[left++]=i;}
        }
        active.resize(left);
        // Each source indexes an original active row at this stage.
        // Apply the recorded XOR masks to all remaining words.
        for(U w=t+1;w<M;w++){
            W* col=mat.data()+(size_t)w*N;
            W tab[8][256];
            for(U h=0;h<8;h++){
                tab[h][0]=0;
                for(U b=0;b<8 && 8*h+b<d;b++){
                    W v=col[src[8*h+b]];
                    for(U e=0;e<(1U<<b);e++)tab[h][e+(1U<<b)]=tab[h][e]^v;
                }
            }
            for(U i:active){
                W a=mask[i];
                if(a) col[i]^=tab[0][a&255]^tab[1][(a>>8)&255]^tab[2][(a>>16)&255]^tab[3][(a>>24)&255]
                      ^tab[4][(a>>32)&255]^tab[5][(a>>40)&255]^tab[6][(a>>48)&255]^tab[7][a>>56];
            }
        }
    }
    printf("%u %u %u\n",rank,large,s-(rank-large));
    for(auto a:active)if(a>=L)printf("%u ",id[a]);
    printf("\n");
}

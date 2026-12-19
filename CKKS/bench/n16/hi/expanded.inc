#include <array>
#include <unordered_map>
#include <stdexcept>
#include <iostream>

// Private to the single-context benchmark. Build once before any timed calls.
namespace {
using Limb = uint64_t;
using Wide = unsigned __int128;
using Row = vector<Limb>;
using Rows = vector<Row>;
static std::unordered_map<const Limb*, Row> matrixT;
static bool useT = true;

void prepareT(EncodingMatrix &em) {
    auto &c=em.scheme.context;
    if(c.N!=65536 || c.K!=6 || c.gamma!=6 || c.T!=14 || !matrixT.empty())
        throw std::runtime_error("unexpected benchmark configuration");
    Limb maxCoeff=0;
    Row coeff(c.N);
    for(auto *matrix:{&em.mU0hatTPreFFT,&em.mU0PreFFT}) {
        for(const auto &layer:*matrix) for(const auto &pt:layer) {
            c.PiINTT(coeff.data(),pt.mx,0);
            const Limb p=c.pVec[0];
            auto &out=matrixT[pt.mx];
            out.resize(c.T*c.N);
            for(long n=0;n<c.N;++n) maxCoeff=max(maxCoeff,min(coeff[n],p-coeff[n]));
            if(maxCoeff>(1ULL<<55)) throw std::runtime_error("message bound exceeded");
            for(int t=0;t<c.T;++t) {
                auto dst=out.data()+t*c.N;
                for(long n=0;n<c.N;++n)
                    dst[n]=coeff[n]>p/2 ? c.tVec[t]-(p-coeff[n]) : coeff[n];
                c.TiNTTAndEqual(dst,t);
            }
        }
    }
    cout<<"T plaintext count="<<matrixT.size()<<" max_scalar="<<maxCoeff<<endl;
}

// One T inner product per baby rotation, shared by all four giant steps.
// Convert each accumulated row back to PQ only after multiplying all diagonals.
vector<Ciphertext> accumulateT(EncodingMatrix &em, Ciphertext &scaled,
        const vector<Limb*> &digits, const vector<int32_t> &rot,
        const vector<Plaintext> &diagonals, int b, int g) {
    auto &c=em.scheme.context;
    const long N=c.N, L=scaled.l, K=c.K, T=c.T;
    const int blocks=(L+K+c.gamma-1)/c.gamma;
    if(g!=16 || b!=4 || diagonals.size()!=63 || digits.size()!=(L+K-1)/K)
        throw std::runtime_error("unexpected BSGS shape");
    // P*bx in PQ has zero P limbs. Use the same full-block lift as the keys.
    Row padded((c.L+K)*N,0);
    c.INTT(padded.data()+K*N,scaled.bx,L);
    auto bxT=c.BaseConvertPQ2T(padded.data());
    array<const SwitchKey*,16> keys{};
    array<Row,16> perm;
    for(int j=0;j<g;++j) {
        if(!rot[j]) throw std::runtime_error("zero baby rotation outside this N16 schedule");
        keys[j]=&em.scheme.GetOrCreateLeftRotKey(em.secretKey,rot[j]);
        perm[j].resize(N);
        c.PermuteNTTIndex(c.FastPow(5,rot[j],c.M),perm[j].data());
    }
    array<const Limb*,63> plain{};
    for(int j=0;j<63;++j) plain[j]=matrixT.at(diagonals[j].mx).data();
    vector<Rows> sums(2*b,Rows(blocks,Row(T*N)));
    vector<Wide> acc(2*b*N);
    Row xa(N), xb(N);
    for(int r=0;r<blocks;++r) for(int t=0;t<T;++t) {
        const long off=t*N;
        const Limb mod=c.tVec[t], hi=c.trVecHigh[t], lo=c.trVecLow[t];
        fill(acc.begin(),acc.end(),0);
        for(int j=0;j<g;++j) {
            const auto &key=*keys[j];
            const Limb *a[4],*z[4],*d[4];
            for(size_t h=0;h<digits.size();++h) {
                a[h]=key.rax[h][r].data()+off;
                z[h]=key.rbx[h][r].data()+off;
                d[h]=digits[h]+off;
            }
            for(long n=0;n<N;++n) {
                Wide x=0,y=bxT[r][off+n];
                for(size_t h=0;h<digits.size();++h) {
                    x+=Wide(d[h][n])*a[h][n];
                    y+=Wide(d[h][n])*z[h][n];
                }
                ModBarrett(xa[n],x,mod,hi,lo);
                ModBarrett(xb[n],y,mod,hi,lo);
            }
            for(long n=0;n<N;++n) {
                const auto k=perm[j][n];
                const Wide x=xa[k],y=xb[k];
                for(int i=0;i<b && g*i+j<63;++i) {
                    const Limb m=plain[g*i+j][off+n];
                    acc[(2*i)*N+n]+=x*m;
                    acc[(2*i+1)*N+n]+=y*m;
                }
            }
        }
        for(int u=0;u<2*b;++u) {
            auto &row=sums[u][r];
            for(long n=0;n<N;++n) ModBarrett(row[off+n],acc[u*N+n],mod,hi,lo);
            c.TiINTTAndEqual(row.data()+off,t);
        }
    }
    vector<Ciphertext> result(b);
    vector<Limb*> ptr(blocks);
    for(int i=0;i<b;++i) {
        auto &ct=result[i];
        ct.N=N; ct.l=L; ct.slots=scaled.slots; ct.scale=scaled.scale*scaled.scale;
        ct.ax=new Limb[(L+K)*N]; ct.bx=new Limb[(L+K)*N];
        for(int channel=0;channel<2;++channel) {
            Limb *dst=channel?ct.bx:ct.ax;
            for(int r=0;r<blocks;++r) {
                ptr[r]=sums[2*i+channel][r].data();
                c.TAddAndEqual(ptr[r],c.halfTPolyT,T);
            }
            c.BaseConvertT2PQl(dst,ptr.data(),L);
            c.TSubAndEqual(dst,c.halfTPolyPQ,L,K);
            em.NTTAndEqual(dst,L,K);
        }
    }
    return result;
}
}
void selectOrdinaryForCheck() { useT=false; }

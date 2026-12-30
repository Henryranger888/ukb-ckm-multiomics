// Independent, one-marker-at-a-time Cox fits with Efron ties.
// Risk sets descend in time. Covariates and each marker are standardized.
// The penalty is lambda*n/2 times squared Euclidean norm, matching lifelines.
#include <cmath>
#include <vector>
#include <thread>
#include <atomic>
#include <algorithm>
using namespace std;
constexpr int M=48;
struct Moment {
    double w, x[M], xx[M*M];
    void clear(){w=0;fill(x,x+M,0.);fill(xx,xx+M*M,0.);}
    inline void add(const double* v, int p, double a) {
        w+=a;
        for(int j=0;j<p;++j) {
            double r=a*v[j];
            x[j]+=r;
            double* z=xx+j*M;
            for(int k=0;k<=j;++k) z[k]+=r*v[k];
        }
    }
};
bool solve(double *A,double *g,int p,double &se) {
    // A is stored lower triangular. Last diagonal of A inverse equals 1/L_last^2.
    for(int i=0;i<p;i++){
        for(int j=0;j<=i;j++){
            double v=A[i*M+j];
            for(int k=0;k<j;k++) v-=A[i*M+k]*A[j*M+k];
            if(i==j){if(!(v>0))return false; A[i*M+j]=sqrt(v);}
            else A[i*M+j]=v/A[j*M+j];
        }
        for(int j=0;j<i;j++)g[i]-=A[i*M+j]*g[j];
        g[i]/=A[i*M+i];
    }
    se=1/A[(p-1)*M+p-1];
    for(int j=p-1;j>=0;j--){
        for(int i=j+1;i<p;i++)g[j]-=A[i*M+j]*g[i];
        g[j]/=A[j*M+j];
    }
    return true;
}
int single(int n,int p,const int* times,const int* ev,const double *X,const double* pro,const double *init,double pen,double* res) {
    double b[M]={},g[M],H[M*M],mu[M],v[M],se=0;
    for(int j=0;j<p-1;j++)b[j]=init[j];
    Moment risk,tie;
    for(int it=0;it<25;it++){
        risk.clear();fill(H,H+M*M,0.);
        for(int j=0;j<p;j++){g[j]=-pen*b[j];H[j*M+j]=pen;}
        for(int i=0;i<n;) {
            int start=i,nd=0;
            do {
                const double *c=X+i*(p-1);
                double eta=b[p-1]*pro[i];
                for(int j=0;j<p-1;j++){v[j]=c[j];eta+=v[j]*b[j];}
                v[p-1]=pro[i];
                if(!(eta<650))return -1;
                double w=exp(eta);
                risk.add(v,p,w);
                if(ev[i]){
                    if(!nd)tie.clear();
                    nd++;tie.add(v,p,w);
                    for(int j=0;j<p;j++) g[j]+=v[j];
                }
                i++;
            }while(i<n && times[i]==times[start]);
            for(int l=0;l<nd;l++) {
                double f=double(l)/nd, inv=1/(risk.w-f*tie.w);
                for(int j=0;j<p;j++){
                    mu[j]=(risk.x[j]-f*tie.x[j])*inv;g[j]-=mu[j];
                    for(int k=0;k<=j;k++){
                        int a=j*M+k;
                        H[a]+=(risk.xx[a]-f*tie.xx[a])*inv-mu[k]*mu[j];
                    }
                }
            }
        }
        if(!solve(H,g,p,se))return -2;
        double norm=0;
        for(int j=0;j<p;j++)norm+=g[j]*g[j];
        const double scale=norm>0.25?0.5/sqrt(norm):1.;
        for(int j=0;j<p;j++)b[j]+=g[j]*scale;
        if(norm<1e-15){res[0]=b[p-1];res[1]=se;return it+1;}
    }
    return -3;
}
extern "C" void cox(int n, int k, int m, int threads,const int *times,const int *event,const double *X,const double *P,const double *init,double penalty,double *out) {
    if(k+1>M)return;
    atomic<int> next(0);
    vector<thread> workers;
    for(int t=0;t<threads;t++) workers.emplace_back([&](){
        for(;;){
            int j=next.fetch_add(1);if(j>=m)break;
            out[3*j+2]=single(n,k+1,times,event,X,P+long(j)*n,init,n*penalty,out+3*j);
        }
    });
    for(auto &w:workers)w.join();
}

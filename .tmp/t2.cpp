#include <cstdio>
#include <vector>
using namespace std;
void thomasSolve(vector<double>& a, vector<double>& b, vector<double>& c,
                 vector<double>& d, vector<double>& u) {
    int n = (int)b.size();
    a[0] = 0.0; c[n - 1] = 0.0;
    c[0] /= b[0]; d[0] /= b[0];
    for (int i = 1; i < n; ++i) {
        double denom = b[i] - a[i] * c[i - 1];
        if (i < n - 1) c[i] /= denom;
        d[i] = (d[i] - a[i] * d[i - 1]) / denom;
    }
    u[n - 1] = d[n - 1];
    for (int i = n - 2; i >= 0; --i) u[i] = d[i] - c[i] * u[i + 1];
}
int main(){
    int N=8; double r=1.28;
    vector<double> a(N),b(N),c(N),d(N),u(N);
    for(int i=0;i<N;++i){a[i]=(i>0)?-r:0;b[i]=1+2*r;c[i]=(i<N-1)?-r:0;d[i]=1;}
    b[N-1]=1+2*r; d[N-1]+=2*r;
    thomasSolve(a,b,c,d,u);
    for(int i=0;i<N;++i) printf("%.6f ",u[i]);
    printf("\n");
    // residual check
    for(int i=0;i<N;++i){a[i]=(i>0)?-r:0;b[i]=1+2*r;c[i]=(i<N-1)?-r:0;d[i]=1;}
    b[N-1]=1+2*r; d[N-1]+=2*r;
    for(int i=0;i<N;++i){double v=b[i]*u[i];if(i>0)v+=a[i]*u[i-1];if(i<N-1)v+=c[i]*u[i+1];
      printf("row%d resid %.3e rhs %.3f\n",i,v-d[i],d[i]);}
}

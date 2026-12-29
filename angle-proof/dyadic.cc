// Dyadic polynomials with a common power of two for all coefficients.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <vector>
#include <algorithm>
namespace py = pybind11;
using namespace std;
using I=__int128;
constexpr I one=I(1)<<100, half=I(1)<<50;
int X,Y;
I mag(I x) { return x<0?-x:x; }
I shift(I a,int k){return a>>min(k,126);}
py::tuple number(I v,int e){
    long long hi=v>>60,lo=v-(I(hi)<<60);
    return py::make_tuple(py::int_(hi).attr("__lshift__")(60).attr("__add__")(lo),e);
}
struct P {
    int x,y,e=0,le=0;
    I loss=0,norm=0;
    vector<I> a;
    P(int w,int h):x(w),y(h),a(w*h){}
    P(int w,int h,int scale,vector<pair<long long,long long>> v):P(w,h){
        if(v.size()!=a.size()||max(w,h)>64||min(w,h)<1)throw range_error("dimensions");
        e=scale;
        for(int i=0;i<int(a.size());i++){
            auto [s,t]=v[i];
            if(mag(s)>=half||mag(t)>=half)throw range_error("input");
            a[i]=s*half+t;
        }
        finish();
    }
    I at(int i,int j)const{return i<x&&j<y?a[i+x*j]:0;}
    I &cell(int i,int j){return a[i+x*j];}
    void finish(){
        if(mag(e)>1000000)throw range_error("scale");
        for(I z:a)norm+=mag(z);
        le=e;
        if(!norm)return;
        int r=0;
        while((norm>>r)>=one/2)r++;
        if(r){
            norm=0;
            for(I &z:a){z>>=r;norm+=mag(z);}
            loss+=I(a.size())<<r;
            e+=r;
        }
        int s=0;
        while(norm<one/4){norm*=2;s++;}
        if(s)for(I &z:a)z<<=s;
        e-=s;
    }
    py::tuple value(int i=0,int j=0)const{return number(at(i,j),e-100);}
};
P add(const P &a,const P &b,int s){
    P c(max(a.x,b.x),max(a.y,b.y));
    c.e=!a.norm?b.e:!b.norm?a.e:max(a.e,b.e);
    for(int j=0;j<c.y;j++)for(int i=0;i<c.x;i++)
        c.cell(i,j)=shift(a.at(i,j),max(0,c.e-a.e))+s*shift(b.at(i,j),max(0,c.e-b.e));
    c.loss=(a.norm&&b.norm&&a.e!=b.e)?c.a.size():0;
    c.finish();return c;
}
// Error below two units. No multiplication wider than 103 bits.
inline I term(I a,I b){
    I h=a>>50,k=b>>50;
    return h*k+((h*(b-(k<<50))+k*(a-(h<<50)))>>50);
}
struct Cut {long long h,l;
    Cut(I a):h(a>>50),l(a-(I(h)<<50)){}
    I times(Cut t)const{return I(h)*t.h+((I(h)*t.l+I(l)*t.h)>>50);}
};
P product(const P &a,const P &b,bool defect=false){
    int w=a.x+b.x-1,h=a.y+b.y-1;
    P c(min(X,w),min(Y,h));
    c.e=a.e+b.e;
    vector<I> z(w*h);
    vector<Cut> v(b.a.begin(),b.a.end());
    for(int l=0;l<a.y;l++)for(int k=0;k<a.x;k++){
        I t=a.at(k,l);
        if(!t||(defect&&!k&&!l))continue;
        int factor=defect?k+l:1;
        Cut q(t);
        for(int j=0;j<b.y;j++)for(int i=0;i<b.x;i++){
            I d=q.times(v[i+b.x*j]);
            z[(l+j)*w+k+i]+=defect?d*factor:d;
        }
    }
    c.loss=2*a.a.size()*b.a.size();
    for(int j=0;j<h;j++)for(int i=0;i<w;i++){
        I t=z[i+w*j];
        if(defect){
            if(!i&&!j)continue;
            t=t/(i+j);c.loss++;
        }
        if(i<c.x&&j<c.y)c.cell(i,j)=t;
        else c.loss+=mag(t);
    }
    c.finish();return c;
}
// Formal series supply guesses. All of them are certified by their residuals.
P guess(const P &a,bool exponential){
    P c(a.x>1?X:1,a.y>1?Y:1);
    c.e=exponential?0:-a.e;
    I f=exponential?one:a.at(0,0);
    for(int j=0;j<c.y;j++)for(int i=0;i<c.x;i++){
        I sum=0;
        for(int l=0;l<=j&&l<a.y;l++)for(int k=0;k<=i&&k<a.x;k++){
            if(k||l)sum+=term(a.at(k,l),c.at(i-k,j-l))*(exponential?k+l:1);
        }
        __float128 v;
        if(exponential)v=i+j?__float128(sum)*ldexp(1.,a.e)/(i+j):one;
        else v=__float128(i+j?-sum:one)*one/f;
        if(!(v>-one*8192&&v<one*8192))throw range_error("series");
        c.cell(i,j)=I(v);
    }
    c.finish();return c;
}
P linear(const P &a,int n,int fun){
    P c(fun==1?min(X,a.x+1):fun==2?1:max(1,a.x-n),a.y);
    c.e=a.e;
    for(int j=0;j<a.y;j++)for(int i=0;i<a.x;i++){
        I t=a.at(i,j);
        if(fun==1){
            I u=t/(i+1);
            if(i+1<c.x)c.cell(i+1,j)=u;
            else c.loss+=mag(u);
            c.cell(0,j)-=u;
            c.loss+=2;
        }else if(fun==2){
            if(!i||n)c.cell(0,j)+=(i%2?n:1)*t;
        }else if(i>=n)c.cell(i-n,j)=t;
    }
    c.finish();return c;
}
// Re-expand the parameter in Chebyshev polynomials, bounded by one.
// Multiplication by t sends T_j to (T_{j-1}+T_{j+1})/2 for j>0.
vector<I> cheb(const P &a){
    vector<I> z(a.a.size());
    for(int i=0;i<a.x;i++){
        I v[65]={};
        for(int j=a.y-1;j>=0;j--){
            I w[65]={a.at(i,j),v[0]};
            for(int k=1;k<a.y-j;k++){
                I t=v[k]>>1;
                w[k+1]+=t;w[k-1]+=t;
            }
            copy(w,w+a.y,v);
        }
        for(int j=0;j<a.y;j++)z[i+j*a.x]=v[j];
    }
    return z;
}
// Interval Horner on dyadic subintervals, retaining the parameter norm.
vector<py::tuple> range_bounds(const P &a,int d){
    if(d<0||d>8)throw range_error("interval");
    int N=1<<d;
    auto coeff=cheb(a);
    vector<py::tuple> result;
    for(int r=-N;r<N;r+=2){
        I u=a.x*a.y*a.y;
        for(int j=0;j<a.y;j++){
            I lo=0,hi=0;
            for(int i=a.x-1;i>=0;i--){
                I p=r*lo,q=r*hi,b=(r+2)*lo,c=(r+2)*hi;
                lo=coeff[i+a.x*j]+(min({p,q,b,c})>>d);
                hi=coeff[i+a.x*j]-((-max({p,q,b,c}))>>d);
            }
            u+=max(mag(lo),mag(hi));
        }
        result.push_back(number(u,a.e-100));
    }
    return result;
}
PYBIND11_MODULE(dyadic,m){
    m.def("shape",[](int x,int y){
        if(min(x,y)<1||max(x,y)>64)throw range_error("degree");
        X=x;Y=y;
    });
    m.def("ranges",&range_bounds);m.def("add",&add);m.def("mul",&product);m.def("guess",&guess);
    m.def("linear",&linear);
    py::class_<P>(m,"P").def(py::init<int,int,int,vector<pair<long long,long long>>>())
        .def("value",&P::value).def("loss",[](P &p){return number(p.loss,p.le-100);})
        .def("size",[](P &p){return number(p.norm,p.e-100);});
}

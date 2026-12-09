#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
using std::vector;

vector<double> read(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("Cannot open "+path);
    vector<double> a; double x;
    while(f>>x) a.push_back(x);
    return a;
}

int main(int argc,char**argv) {
    const std::string dir=argv[1], method=argv[2];
    const double tol=std::stod(argv[3]);
    const int fix=argc>4?std::stoi(argv[4]):0;
    const double Tr=argc>5?std::stod(argv[5]):50;
    const double uc=argc>6?std::stod(argv[6]):1;
    const auto xc=read(dir+"/xc.dat"),yc=read(dir+"/yc.dat");
    const auto u=read(dir+"/u.dat"),v=read(dir+"/v.dat");
    const int ni=xc.size()+1,nj=yc.size()+1,N=ni*nj;
    auto ix=[nj](int i,int j){return i*nj+j;};
    vector<double> xp(ni),yp(nj);
    for(int i=1;i<ni-1;i++)xp[i]=.5*(xc[i]+xc[i-1]);
    for(int j=1;j<nj-1;j++)yp[j]=.5*(yc[j]+yc[j-1]);
    xp[0]=xc.front();xp.back()=xc.back();yp[0]=yc.front();yp.back()=yc.back();
    int ja0=-1,ja1=-1,jc0=-1,jc1=-1;
    for(int j=0;j<nj;j++)if(u[ix(0,j)]>.7){if(ja0<0)ja0=j;ja1=j;}
    for(int j=0;j<nj;j++)if(u[ix(ni-1,j)]>.7){if(jc0<0)jc0=j;jc1=j;}
    vector<double>E(N),W(N),A(N),S(N),P(N),b(N),Fe(N),Fw(N),Fn(N),Fs(N),wb(N),eb(N);
    for(int i=1;i<ni-1;i++)for(int j=1;j<nj-1;j++) {
        int z=ix(i,j);double dx=xc[i]-xc[i-1],dy=yc[j]-yc[j-1];
        Fe[z]=.5*(u[ix(i+1,j)]+u[z])*dy;
        Fw[z]=.5*(u[z]+u[ix(i-1,j)])*dy;
        Fn[z]=.5*(v[ix(i,j+1)]+v[z])*dx;
        Fs[z]=.5*(v[z]+v[ix(i,j-1)])*dx;
        double de=.02*dy/(xp[i+1]-xp[i]),dw=.02*dy/(xp[i]-xp[i-1]);
        double dn=.02*dx/(yp[j+1]-yp[j]),ds=.02*dx/(yp[j]-yp[j-1]);
        E[z]=std::max({-Fe[z],de-Fe[z]/2,0.});
        W[z]=std::max({Fw[z],dw+Fw[z]/2,0.});
        A[z]=std::max({-Fn[z],dn-Fn[z]/2,0.});
        S[z]=std::max({Fs[z],ds+Fs[z]/2,0.});
        if(i==1) {
            if(j>=ja0&&j<=ja1) {
                dw=.02*dy/(xp[1]-xc[0]);Fw[z]=dy;
                wb[z]=fix>=2?dw+Fw[z]:std::max({Fw[z],dw+Fw[z]/2,0.});
                W[z]=0;b[z]+=wb[z]*20;
            } else {
                Fw[z]=u[ix(0,j)]*dy;
                W[z]=std::max({Fw[z],Fw[z]/2,0.});
            }
        }
        if(i==ni-2) {
            if(j>=jc0&&j<=jc1) {Fe[z]=uc*dy;E[z]=std::max({-Fe[z],-Fe[z]/2,0.});}
            else {
                de=.02*dy/(xc[i]-xp[i]);Fe[z]=u[ix(ni-1,j)]*dy;
                eb[z]=de;E[z]=fix>=1?0:std::max({-Fe[z],de-Fe[z]/2,0.});b[z]+=eb[z]*Tr;
            }
        }
        if(j==1) {Fs[z]=v[ix(i,0)]*dx;S[z]=std::max({Fs[z],Fs[z]/2,0.});}
        if(j==nj-2) {Fn[z]=v[ix(i,nj-1)]*dx;A[z]=std::max({-Fn[z],-Fn[z]/2,0.});}
        P[z]=E[z]+W[z]+A[z]+S[z]+wb[z]+eb[z]+Fe[z]-Fw[z]+Fn[z]-Fs[z];
    }
    vector<double>T(N),old(N),lower(ni-2),diag(ni-2),upper(ni-2),rhs(ni-2);
    double reported=0,resid=0,normalizer=0;int iteration=0;
    for(iteration=1;iteration<=10000;iteration++) {
        old=T;resid=0;
        if(method=="GS") {
            for(int i=1;i<ni-1;i++)for(int j=1;j<nj-1;j++) {
                int z=ix(i,j);
                T[z]=(E[z]*T[ix(i+1,j)]+W[z]*T[ix(i-1,j)]+A[z]*T[ix(i,j+1)]+S[z]*T[ix(i,j-1)]+b[z])/P[z];
                resid+=std::abs(E[z]*old[ix(i+1,j)]+W[z]*T[ix(i-1,j)]+A[z]*old[ix(i,j+1)]+S[z]*T[ix(i,j-1)]+b[z]-P[z]*old[z]);
            }
        } else {
            int n=ni-2;
            for(int j=1;j<nj-1;j++) {
                for(int i=1;i<ni-1;i++) {
                    int z=ix(i,j),m=i-1;
                    lower[m]=-W[z];diag[m]=P[z];upper[m]=-E[z];
                    rhs[m]=A[z]*T[ix(i,j+1)]+S[z]*T[ix(i,j-1)]+b[z];
                    if(i==1)rhs[m]+=W[z]*T[ix(0,j)];
                    if(i==ni-2)rhs[m]+=E[z]*T[ix(ni-1,j)];
                    resid+=std::abs(E[z]*old[ix(i+1,j)]+W[z]*T[ix(i-1,j)]+A[z]*old[ix(i,j+1)]+S[z]*T[ix(i,j-1)]+b[z]-P[z]*old[z]);
                }
                for(int m=1;m<n;m++) {double factor=lower[m]/diag[m-1];diag[m]-=factor*upper[m-1];rhs[m]-=factor*rhs[m-1];}
                T[ix(ni-2,j)]=rhs[n-1]/diag[n-1];
                for(int m=n-2;m>=0;m--) {int i=m+1;T[ix(i,j)]=(rhs[m]-upper[m]*T[ix(i+1,j)])/diag[m];}
            }
        }
        for(int j=ja0;j<=ja1;j++)T[ix(0,j)]=20;
        for(int j=1;j<nj-1;j++)if(j<ja0||j>ja1)T[ix(0,j)]=T[ix(1,j)];
        for(int j=jc0;j<=jc1;j++)T[ix(ni-1,j)]=T[ix(ni-2,j)];
        for(int j=jc1+1;j<nj-1;j++)T[ix(ni-1,j)]=Tr;
        for(int i=1;i<ni-1;i++){T[ix(i,0)]=T[ix(i,1)];T[ix(i,nj-1)]=T[ix(i,nj-2)];}
        double mean=0;for(int j=jc0;j<=jc1;j++)mean+=T[ix(ni-1,j)];mean/=(jc1-jc0+1);
        normalizer=.136*std::abs(20-mean);reported=resid/normalizer;
        if(reported<tol)break;
    }
    double trueL1=0,sumR=0,mean=0,volume=0,minimum=1e10,maximum=-1e10,maxDiv=0;
    double discreteBoundary=0,extraRight=0,inletDiscrepancy=0,wallMassIn=0,wallMassOut=0;
    for(int i=1;i<ni-1;i++)for(int j=1;j<nj-1;j++) {
        int z=ix(i,j);double r=b[z]+E[z]*T[ix(i+1,j)]+W[z]*T[ix(i-1,j)]+A[z]*T[ix(i,j+1)]+S[z]*T[ix(i,j-1)]-P[z]*T[z];
        trueL1+=std::abs(r);sumR+=r;double vol=(xc[i]-xc[i-1])*(yc[j]-yc[j-1]);mean+=vol*T[z];volume+=vol;
        minimum=std::min(minimum,T[z]);maximum=std::max(maximum,T[z]);maxDiv=std::max(maxDiv,std::abs(Fe[z]-Fw[z]+Fn[z]-Fs[z]));
        if(i==1) {
            discreteBoundary+=(W[z]+wb[z]-Fw[z])*T[z]-W[z]*T[ix(0,j)]-wb[z]*20;
            if(j>=ja0&&j<=ja1) {
                double D=.02*(yc[j]-yc[j-1])/(xp[1]-xc[0]);
                inletDiscrepancy+=(D-(wb[z]-Fw[z]))*(T[z]-20);
            } else wallMassIn+=Fw[z];
        }
        if(i==ni-2) {
            discreteBoundary+=(E[z]+eb[z]+Fe[z])*T[z]-E[z]*T[ix(ni-1,j)]-eb[z]*Tr;
            if(j<jc0||j>jc1) {extraRight+=E[z]*(Tr-T[z]);wallMassOut+=Fe[z];}
        }
        if(j==1)discreteBoundary+=(S[z]-Fs[z])*T[z]-S[z]*T[ix(i,0)];
        if(j==nj-2)discreteBoundary+=(A[z]+Fn[z])*T[z]-A[z]*T[ix(i,nj-1)];
    }
    double Qin=0,Qout=0,Qright=0,mdin=0,mdout=0;
    for(int j=ja0;j<=ja1;j++){double dy=yc[j]-yc[j-1];Qin-=20*dy;Qin+=.02*(T[ix(1,j)]-20)*dy/(xp[1]-xc[0]);mdin+=dy;}
    for(int j=jc0;j<=jc1;j++){double dy=yc[j]-yc[j-1];Qout+=uc*T[ix(ni-2,j)]*dy;mdout+=uc*dy;}
    for(int j=1;j<nj-1;j++)if(j<jc0||j>jc1)Qright-=.02*(Tr-T[ix(ni-2,j)])*(yc[j]-yc[j-1])/(xc[ni-2]-xp[ni-2]);
    int mid=0;double ymean=0;for(double y:yc)ymean+=y;ymean/=yc.size();
    for(int j=1;j<(int)yc.size();j++)if(std::abs(yc[j]-ymean)<std::abs(yc[mid]-ymean))mid=j;
    double midError=0;
    if(fix==0&&tol==1e-3&&Tr==50&&uc==1){auto saved=read(dir+"/midline_"+method+".dat");for(int i=1;i<ni;i++)midError=std::max(midError,std::abs(T[ix(i,mid)]-saved[(i-1)*2+1]));}
    std::cout<<std::setprecision(12)<<"method="<<method<<" nx="<<ni-2<<" tol="<<tol<<" fix="<<fix<<" Tr="<<Tr<<" uc="<<uc
      <<" iterations="<<iteration<<" reported_eps="<<reported<<" true_eps="<<trueL1/normalizer<<" physical_eps="<<trueL1/(mdin*std::abs(20-Qout/mdout))
      <<" Tout="<<Qout/mdout<<" mean="<<mean/volume<<" Tmin="<<minimum<<" Tmax="<<maximum<<" max_dF="<<maxDiv
      <<" Qin="<<Qin<<" Qout="<<Qout<<" Qright="<<Qright<<" Qnet="<<Qin+Qout+Qright
      <<" imbalance="<<100*std::abs(Qin+Qout+Qright)/(std::abs(Qin)+std::abs(Qout)+std::abs(Qright))
      <<" op_boundary="<<discreteBoundary<<" sumR="<<sumR<<" extra_right="<<extraRight<<" inlet_discrepancy="<<inletDiscrepancy
      <<" side_mass_in="<<wallMassIn<<" side_mass_out="<<wallMassOut<<" saved_midline_diff="<<midError<<"\n";
    if(argc>7) {std::ofstream out(argv[7]);out<<std::setprecision(17);for(int i=0;i<ni;i++)for(int j=0;j<nj;j++)out<<T[ix(i,j)]<<"\n";}
}

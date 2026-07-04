// ================================================================
//  6G Sub-THz Hybrid RIS City Simulator — FINAL THESIS BUILD
//  Architecture: Rakesh Arch (Outer AI Inward, Inner STD Outward)
//  Physics Update: Strict Spatial Filtering & Dynamic Bounds
// ================================================================
#include "ns3/core-module.h"
#include "ns3/network-module.h"
#include "ns3/mobility-module.h"
#include "ns3/internet-module.h"
#include "ns3/applications-module.h"
#include "ns3/propagation-loss-model.h"
#include "ns3/lte-module.h"
#include "ns3/flow-monitor-module.h"
#include "ns3/point-to-point-module.h"
#include <cmath>
#include <complex>
#include <vector>
#include <map>
#include <iomanip>
#include <iostream>
#include <fstream>
#include <random>
#include <algorithm>
#include <numeric>
#include <ctime>

using namespace ns3;
using cd = std::complex<double>;

int    NUM_CELLS      = 19;
const int RIS_PC      = 6;
const int AI_PC       = 3;
int    NUM_USERS      = 60;
double CELL_RADIUS    = 150.0;
double SIM_DUR        = 30.0;
double DT             = 0.05;
int    FAST_MODE      = 0;
int    SEED           = 0;
double RIS_N          = 4096.0; // Parameterized

const double FREQ     = 140.0e9;
const double BW       = 2.0e9;
const double TX_DBM   = 46.0;
const double ANT_G    = 100.0;
const double POL      = 0.5;
const double EFF      = 0.85;
const double MC_DB    = -20.0;
const double STALE    = 0.250;
const double SPD_LO   = 1.5;
const double SPD_HI   = 12.0;

// --- 3GPP TR 38.901 UMi Reference Parameters ---
const double BLK_P    = 0.10;   // 10% Blockage Probability
const double BLK_DB   = 25.0;
const double RAIN     = 5.0;
const double OUT_DB   = -7.0;   // 3GPP QPSK 1/3 minimum decoding threshold
// -----------------------------------------------

const double TEMP_K   = 293.15;
const double PRESS    = 1013.25;
const double HUM      = 0.50;
const double ADC_B    = 6.0;
const double IQ_DB    = 25.0;
const double DAC_DB   = 12.0;
const double PN       = 0.12;
const double PILOT    = 0.10;
const double SGAP     = 2.0;
const double SH_D     = 25.0;
const double COOP_THR = 5.0;

double WL, SIGMA_EL, NOISE_DBM, UPA_BW, TC;
int    RIS_NX, RIS_NY;

enum RisType { RIS_AI = 0, RIS_STD = 1 };

std::random_device rd_dev;
static std::mt19937 gRng(rd_dev());

NodeContainer gTow, gRis, gUE;
std::vector<Vector>  gBsPos, gRisPos, gRisN;
std::vector<RisType> gRisT;
std::vector<int>     gUCell;
std::vector<double>  gSpd, gDir, gDirT;
std::vector<bool>    gBlk;
std::vector<Vector>  gSched;
std::vector<std::vector<double>> gLS, gRS;
std::vector<int>     gLBeam;
std::vector<bool>    gEdge;

double DbmW(double d) { return std::pow(10.0, d/10.0)*1e-3; }
double WDbm(double w) { return w<=1e-20 ? -200.0 : 10.0*std::log10(w*1e3); }
inline Vector Pos(Ptr<Node> n) { return n->GetObject<MobilityModel>()->GetPosition(); }

static std::map<int,double> gP676C, gRainC, gLosC, gNlosC;

double P676(double f, double dm) {
    int key = (int)std::round(dm);
    auto it = gP676C.find(key);
    if(it != gP676C.end()) return it->second;
    double fg=f*1e-9, p=PRESS, T=TEMP_K;
    double rw=HUM*6.112e2*std::exp(17.67*(T-273.15)/(T-29.65))/(461.5*T);
    double th=300.0/T;
    auto L=[&](double f0,double a1,double a2,double a3,double a4,double a5,double a6)->double{
        double df=a3*1e-4*(p*std::pow(th,a4)+1.1*rw*th);
        double d2=df*df;
        double dlt=(a5+a6*th)*1e-4*p*std::pow(th,0.8);
        double fi=(fg-f0)/(fg+f0);
        return a1*1e-7*p*std::pow(th,3)*std::exp(a2*(1.0-th))*((df+fi*dlt)/((fg-f0)*(fg-f0)+d2)+(df-fi*dlt)/((fg+f0)*(fg+f0)+d2));
    };
    static const double O2[][7]={{118.750,9.380,0.0,1.139,1.0,0.0,0.0},{56.264,7.428,-0.630,1.685,1.0,0.0,0.0},{58.446,3.678,-0.630,1.590,0.90,0.0,0.0},{59.591,2.438,-0.640,1.640,0.91,0.0,0.0}};
    static const double H2O[][7]={{22.235,0.1090,2.143,2.811,4.80,0.69,1.0},{67.814,0.0011,8.730,2.858,4.93,0.69,1.0},{119.996,0.0007,8.347,2.983,4.78,0.70,1.0}};
    double No2=0; for(auto& r:O2) No2+=L(r[0],r[1],r[2],r[3],r[4],r[5],r[6]);
    double Nw=0;  for(auto& r:H2O) Nw+=L(r[0],r[1],r[2],r[3],r[4],r[5],r[6]);
    double v=(0.1820*fg*(No2+Nw))*dm/1000.0; gP676C[key]=v; return v;
}

double RainDB(double f, double dm) {
    int key=(int)std::round(dm); auto it=gRainC.find(key); if(it!=gRainC.end()) return it->second;
    double fg=f*1e-9; double v=0.000162*std::pow(fg,1.47)*std::pow(RAIN,1.26-0.021*std::log10(fg))*dm/1000.0;
    gRainC[key]=v; return v;
}

double PathLoss(double d, double f) {
    int key=(int)std::round(d); auto it=gLosC.find(key);
    if(it==gLosC.end()){
        double fs=20*std::log10(std::max(d,1.0))+20*std::log10(f)-147.55+P676(f,d)+RainDB(f,d);
        double nl=fs+13.54+39.08*std::log10(std::max(d,1.0))-0.3;
        gLosC[key]=fs; gNlosC[key]=nl;
    }
    double lp=d<=18?1.0:(18.0/d)+std::exp(-d/36.0)*(1.0-18.0/d);
    std::uniform_real_distribution<double> u(0,1); return u(gRng)<lp ? gLosC[key] : gNlosC[key];
}

double NFS(double d) { double D=RIS_NX*(WL*0.5), dr=2*D*D/WL; return d>=dr ? 1.0 : std::max(0.10,d/dr); }
double KdB(double d) { return std::max(0.0,13.0-0.03*d); }
double MCLoss() { return 1.0-std::pow(10.0,MC_DB/10.0)*(RIS_N-1.0)/RIS_N; }
double HWNoise(double sw, double bw) {
    double na=sw/std::pow(10.0,(6.02*ADC_B+1.76)/10.0);
    double nd=sw*std::pow(10.0,-DAC_DB/10.0)*std::exp(-1.0/std::pow(10.0,-DAC_DB/10.0));
    double nc=sw*PN*PN*(bw/120e3-1.0)/(3.0*bw/120e3);
    double ni=sw*std::pow(10.0,-IQ_DB/10.0); return na+nd+nc+ni;
}

double RisDG(int ri, Vector bs, Vector ue) {
    Vector rp=gRisPos[ri], n=gRisN[ri];
    double ix=rp.x-bs.x, iy=rp.y-bs.y, iz=rp.z-bs.z, r2=std::max(0.1, std::sqrt(ix*ix+iy*iy+iz*iz));
    double ci=(ix*n.x+iy*n.y+iz*n.z)/r2; 
    
    // --- ICI STRICT FILTERING ---
    if(ci > 0.20) return 0; 
    
    double rx=ue.x-rp.x, ry=ue.y-rp.y, rz=ue.z-rp.z, rr=std::max(0.1, std::sqrt(rx*rx+ry*ry+rz*rz));
    double cr=(rx*n.x+ry*n.y+rz*n.z)/rr; 
    if(cr < -0.20) return 0; 
    
    return std::max(0.0,(-ci)*cr);
}

double AF2D(Vector rp, Vector tgt, Vector ue) {
    double ddx=tgt.x-ue.x, ddy=tgt.y-ue.y; if(ddx*ddx+ddy*ddy<0.01) return 1.0;
    double tx=tgt.x-rp.x, ty=tgt.y-rp.y, tz=tgt.z-rp.z, rt=std::max(0.1,std::sqrt(tx*tx+ty*ty+tz*tz));
    double ux=ue.x-rp.x, uy=ue.y-rp.y, uz=ue.z-rp.z, ru=std::max(0.1,std::sqrt(ux*ux+uy*uy+uz*uz));
    auto s2=[](double psi,int N)->double{ if(std::fabs(psi)<1e-7) return 1.0; double v=std::sin(N*psi)/(N*std::sin(psi)); return v*v; };
    return s2(M_PI*0.5*std::sin(std::atan2(uy,ux)-std::atan2(ty,tx)),RIS_NX) * s2(M_PI*0.5*std::sin(std::asin(std::max(-1.0,std::min(1.0,uz/ru))) - std::asin(std::max(-1.0,std::min(1.0,tz/rt)))),RIS_NY);
}

struct SVCh { struct Ray { double delay,gdb,aoa,aod; }; struct Cl  { double tc,aoa,aod; std::vector<Ray> rays; }; std::vector<Cl> cls; };
SVCh MakeSV(double d) {
    std::exponential_distribution<double> ec(0.5),er(1.0); std::uniform_real_distribution<double> ua(-M_PI,M_PI); std::normal_distribution<double> as(0,15*M_PI/180);
    SVCh ch; double t=0,tb=d/3e8;
    for(int ci=0;ci<3;++ci){
        SVCh::Cl c; c.tc=tb+(ci==0?0:ec(gRng)); c.aoa=ua(gRng); c.aod=ua(gRng); double Gc=-10*std::log10(std::exp(1.0))*t/20e-9; t=c.tc; double tr=0;
        for(int ri=0;ri<12;++ri){ SVCh::Ray r; r.delay=c.tc+(ri==0?0:er(gRng)); r.gdb=Gc-10*std::log10(std::exp(1.0))*tr/5e-9; r.aoa=c.aoa+as(gRng); r.aod=c.aod+as(gRng); tr+=r.delay-c.tc; c.rays.push_back(r); }
        ch.cls.push_back(c); t+=ec(gRng);
    } return ch;
}
cd SVGain(const SVCh& ch, double f) { cd h(0,0); double om=2*M_PI*f; for(const auto& cl:ch.cls) for(const auto& r:cl.rays){ double a=std::pow(10,r.gdb/20),ph=-om*r.delay; h+=cd(a*std::cos(ph),a*std::sin(ph)); } return h; }
std::vector<SVCh>   gSVC;
std::vector<Vector> gLPos;

struct EKF {
    double x,y,vx,vy,ax,ay; double P[36]; bool init;
    EKF():x(0),y(0),vx(0),vy(0),ax(0),ay(0),init(false){ for(int k=0;k<36;++k) P[k]=0; P[0]=P[7]=100; P[14]=P[21]=25; P[28]=P[35]=4; }
    double& p(int i,int j){ return P[i*6+j]; }
    void predict(double dt){
        x+=vx*dt+0.5*ax*dt*dt; y+=vy*dt+0.5*ay*dt*dt; vx+=ax*dt; vy+=ay*dt;
        double sj=2,dt2=dt*dt,dt4=dt2*dt2;
        p(0,0)+=2*p(0,2)*dt+p(2,2)*dt2+sj*dt4*.25; p(1,1)+=2*p(1,3)*dt+p(3,3)*dt2+sj*dt4*.25;
        p(2,2)+=2*p(2,4)*dt+p(4,4)*dt2+sj*dt2; p(3,3)+=2*p(3,5)*dt+p(5,5)*dt2+sj*dt2; p(4,4)+=sj; p(5,5)+=sj;
    }
    void update(double mx,double my){
        double R=2, Kx=p(0,0)/(p(0,0)+R), Ky=p(1,1)/(p(1,1)+R), Kvx=p(2,0)/(p(0,0)+R), Kvy=p(3,1)/(p(1,1)+R), Kax=p(4,0)/(p(0,0)+R), Kay=p(5,1)/(p(1,1)+R);
        double ix=mx-x, iy=my-y; x+=Kx*ix; y+=Ky*iy; vx+=Kvx*ix; vy+=Kvy*iy; ax+=Kax*ix; ay+=Kay*iy;
        p(0,0)*=(1-Kx); p(1,1)*=(1-Ky); p(2,2)*=(1-Kvx); p(3,3)*=(1-Kvy); p(4,4)*=(1-Kax); p(5,5)*=(1-Kay);
    }
};
std::vector<EKF> gEKF;

Vector EKFPred(int uid, Vector st, double vx, double vy) {
    EKF& s=gEKF[uid]; if(!s.init){ s.x=st.x; s.y=st.y; s.vx=vx; s.vy=vy; s.init=true; }
    s.update(st.x,st.y); EKF tmp=s; tmp.predict(STALE); return Vector(tmp.x,tmp.y,st.z);
}

class CTS {
    struct Arm { double a=1,b=1; int n=0; }; std::vector<Arm> arms; double dc;
public:
    CTS(int na=16,double d=0.985):arms(na),dc(d){}
    int select(){
        double best=-1e30; int bst=0;
        for(int i=0;i<(int)arms.size();++i){
            std::gamma_distribution<double> ga(arms[i].a,1),gb(arms[i].b,1);
            double sa=ga(gRng),sb=gb(gRng),s=(sa+sb<1e-12)?.5:sa/(sa+sb); if(s>best){ best=s; bst=i; }
        } return bst;
    }
    Vector offset(Vector tgt, Vector rp, int beam){
        int az=beam%4,el=beam/4; double azo=(az-1.5)*UPA_BW, elo=(el-1.5)*UPA_BW*.5;
        double dx=tgt.x-rp.x, dy=tgt.y-rp.y, dz=tgt.z-rp.z, dist=std::max(0.1,std::sqrt(dx*dx+dy*dy));
        double ang=std::atan2(dy,dx)+azo, elev=std::atan2(dz,dist)+elo, nd=dist/std::max(0.1,std::cos(elev));
        return Vector(rp.x+nd*std::cos(ang),rp.y+nd*std::sin(ang),rp.z+nd*std::sin(elev));
    }
    void reward(int beam,double sinr){
        double r=std::max(0.0,std::min(1.0,(sinr+10)/40.0));
        for(auto& a:arms){ a.a=1+dc*(a.a-1); a.b=1+dc*(a.b-1); }
        arms[beam].a+=r; arms[beam].b+=(1-r); arms[beam].n++;
    }
};
std::vector<std::vector<CTS>> gCTS;

class Jakes {
    int M; std::vector<double> al,ph; double fd;
public:
    Jakes(double f):M(8),fd(std::max(0.01,f)){
        std::uniform_real_distribution<double> d(-M_PI,M_PI);
        for(int n=1;n<=M;++n){ al.push_back((2*M_PI*n-M_PI+d(gRng))/(4*M)); ph.push_back(d(gRng)); }
    }
    void setFd(double f){ fd=std::max(0.01,f); }
    cd get(double t){
        double re=0,im=0; for(int n=0;n<M;++n){ double th=2*M_PI*fd*t*std::cos(al[n])+ph[n]; re+=std::cos(th); im+=std::sin(th); }
        return cd(re,im)/std::sqrt((double)M);
    }
};
std::vector<std::vector<Jakes*>> gFDir,gFR1,gFR2;
std::vector<std::vector<cd>>     gSD,gSR1,gSR2;

double PhaseErr(bool ai, double rx) {
    std::normal_distribution<double> pn(0,PN); double osc=pn(gRng);
    if(!ai){ std::uniform_real_distribution<double> qu(-M_PI/std::pow(2,4.0),M_PI/std::pow(2,4.0)); return osc+qu(gRng); }
    double psnr=rx/std::max(1e-20,DbmW(NOISE_DBM)/PILOT), mmse=1/std::sqrt(1+psnr), aq=8+.5*std::log2(1+psnr);
    std::normal_distribution<double> aqn(0,M_PI/std::pow(2,aq)); return osc*mmse+aqn(gRng);
}

std::vector<std::vector<int>> gNear;
void BuildNear(){
    gNear.resize(NUM_CELLS); int lim=std::min(6,NUM_CELLS-1);
    for(int b=0;b<NUM_CELLS;++b){
        std::vector<std::pair<double,int>> dv;
        for(int i=0;i<NUM_CELLS;++i) if(i!=b) dv.push_back({CalculateDistance(gBsPos[b],gBsPos[i]),i});
        std::sort(dv.begin(),dv.end()); for(int k=0;k<lim;++k) gNear[b].push_back(dv[k].second);
    }
}

int BestAIRis(int cell, Vector ue, Vector bs){
    int best=-1; double bsc=-1e30;
    for(int k=0;k<RIS_PC;++k){
        int gk=cell*RIS_PC+k; if(gRisT[gk]!=RIS_AI) continue;
        double dg=RisDG(gk,bs,ue); if(dg<1e-4) continue;
        double d=CalculateDistance(gRisPos[gk],ue), sc=dg/(d*d+1);
        if(sc>bsc){ bsc=sc; best=k; }
    } return best;
}

double ComputePower(int cell, int u, Vector tgt, bool is_int){
    Vector bP=Pos(gTow.Get(cell)), uP=Pos(gUE.Get(u));
    double sh=std::pow(10,gLS[cell][u]/10), d=std::max(1.0,CalculateDistance(bP,uP));
    double pdir=DbmW(TX_DBM-PathLoss(d,FREQ))*ANT_G*sh, fA=std::abs(gSD[cell][u]); pdir*=fA*fA;

    int best=-1; double bsc=-1e30;
    for(int k=0;k<RIS_PC;++k){
        int gk=cell*RIS_PC+k; double dg=RisDG(gk,bP,uP); if(dg<1e-4) continue;
        double dk=CalculateDistance(gRisPos[gk],uP), sc=dg/(dk*dk+1);
        if(sc>bsc){ bsc=sc; best=k; }
    }
    if(best<0) return pdir;

    int gr=cell*RIS_PC+best; bool is_ai=(gRisT[gr]==RIS_AI);
    if(is_int){ double dg=RisDG(gr,bP,uP); if(dg<0.02) return pdir; }

    double d1=std::max(1.0,CalculateDistance(bP,gRisPos[gr])), d2=std::max(1.0,CalculateDistance(gRisPos[gr],uP));
    double nf1=NFS(d1), nf2=NFS(d2);
    double ab1=std::pow(10,-(P676(FREQ,d1)+RainDB(FREQ,d1))/10), ab2=std::pow(10,-(P676(FREQ,d2)+RainDB(FREQ,d2))/10);
    double mc=MCLoss(), dg=RisDG(gr,bP,uP), af=AF2D(gRisPos[gr],tgt,uP)*dg;
    double sig=RIS_N*RIS_N*SIGMA_EL*EFF*EFF*mc*mc*af;
    double pgeo=DbmW(TX_DBM)*ANT_G*ANT_G*sig/((4*M_PI)*(4*M_PI)*d1*d1*d2*d2)*POL*nf1*nf2*ab1*ab2;
    double K=std::pow(10,KdB(.5*(d1+d2))/10), sR=std::pow(10,gRS[cell][u]/10);
    double svg=std::abs(SVGain(gSVC[u],FREQ)), rice=std::sqrt(K/(K+1))+std::sqrt(1.0/(K+1))*svg;
    double hr=std::sqrt(pgeo)*std::abs(gSR1[cell][best])*std::sqrt(sR)*std::abs(gSR2[cell][u])*rice;
    double perr=PhaseErr(is_ai,pdir), fPh=std::arg(gSD[cell][u]);
    cd hd=std::polar(fA*std::sqrt(DbmW(TX_DBM-PathLoss(d,FREQ))*ANT_G*sh),fPh), hrc=std::polar(hr,fPh+perr);
    double hw=HWNoise(std::norm(hd)+std::norm(hrc),BW), wb=300e3/BW;
    double pwr=wb*std::norm(hd+hrc)+(1-wb)*(std::norm(hd)+std::norm(hrc));
    return std::max(0.0,pwr-hw);
}

class Ris6gPropLoss : public PropagationLossModel {
public:
    static TypeId GetTypeId(){
        static TypeId tid=TypeId("ns3::Ris6gPropLoss").SetParent<PropagationLossModel>().SetGroupName("Propagation").AddConstructor<Ris6gPropLoss>();
        return tid;
    }
    Ris6gPropLoss(){}
private:
    double DoCalcRxPower(double txDbm,Ptr<MobilityModel>a,Ptr<MobilityModel>b)const override{
        Ptr<Node> tx=a->GetObject<Node>(), rx=b->GetObject<Node>();
        if(!tx||!rx) return txDbm-200;
        int tid=tx->GetId(), rid=rx->GetId(), tb=(int)gTow.Get(0)->GetId(), ub=(int)gUE.Get(0)->GetId();
        if(tid>=tb&&tid<tb+NUM_CELLS&&rid>=ub&&rid<ub+NUM_USERS){
            int bi=tid-tb, ui=rid-ub;
            Vector sc=bi<(int)gSched.size()?gSched[bi]:Pos(gUE.Get(ui));
            return WDbm(ComputePower(bi,ui,sc,bi!=gUCell[ui]));
        }
        double d=std::max(1.0,CalculateDistance(a->GetPosition(),b->GetPosition()));
        return txDbm-PathLoss(d,FREQ);
    }
    int64_t DoAssignStreams(int64_t s)override{return 0;}
};
NS_OBJECT_ENSURE_REGISTERED(Ris6gPropLoss);

struct Stats { double sum_tp=0,sum_si=0,sum_edge=0; long long cnt=0,out=0,edge_cnt=0; std::vector<double> cdf; };
Stats gST;
ApplicationContainer gSink;
std::vector<double>  gTcpGp;

void CollectGp(){
    double tot=0; int c=0;
    for(uint32_t i=0;i<gSink.GetN();++i){ auto sk=DynamicCast<PacketSink>(gSink.Get(i)); if(sk&&sk->GetTotalRx()>0){ tot+=sk->GetTotalRx()*8.0/SIM_DUR/1e6; c++; } }
    gTcpGp.push_back(c>0?tot/c:0);
    if(Simulator::Now().GetSeconds()<SIM_DUR-1) Simulator::Schedule(Seconds(5),&CollectGp);
}

void Monitor(){
    static int ts=0; ts++; double t=Simulator::Now().GetSeconds(); bool rec=(ts%5==0);

    std::uniform_real_distribution<double> uD(0,2*M_PI); std::normal_distribution<double> dSp(0,0.3);
    for(int i=0;i<NUM_USERS;++i){
        gDirT[i]-=DT;
        if(gDirT[i]<=0){
            gDir[i]=uD(gRng); gSpd[i]=std::max(SPD_LO,std::min(SPD_HI,gSpd[i]+dSp(gRng)));
            std::uniform_real_distribution<double> uT(1,4); gDirT[i]=uT(gRng);
            for(int b=0;b<NUM_CELLS;++b){ gFDir[b][i]->setFd(gSpd[i]/WL); gFR2[b][i]->setFd(gSpd[i]/WL); }
        }
    }
    for(int b=0;b<NUM_CELLS;++b){
        for(int k=0;k<RIS_PC;++k)  gSR1[b][k]=gFR1[b][k]->get(t);
        for(int u=0;u<NUM_USERS;++u){ gSD[b][u]=gFDir[b][u]->get(t); gSR2[b][u]=gFR2[b][u]->get(t); }
    }
    if(ts%10==0){
        std::normal_distribution<double> nd(0,1);
        for(int i=0;i<NUM_USERS;++i){
            Vector cp=Pos(gUE.Get(i)); int bc=gUCell[i]; if(bc<0) continue;
            double dm=CalculateDistance(cp,gBsPos[bc]);
            if(dm>0.5){
                double cD=std::exp(-dm/SH_D);
                for(int b=0;b<NUM_CELLS;++b){ gLS[b][i]=cD*gLS[b][i]+std::sqrt(std::max(0.0,1-cD*cD))*4*nd(gRng); gRS[b][i]=cD*gRS[b][i]+std::sqrt(std::max(0.0,1-cD*cD))*4*nd(gRng); }
            }
            if(CalculateDistance(cp,gLPos[i])>2){ gSVC[i]=MakeSV(std::max(1.0,dm)); gLPos[i]=cp; }
        }
    }
    if(ts%40==0){
        std::uniform_real_distribution<double> bp(0,1);
        for(int i=0;i<NUM_USERS;++i){
            bool was=gBlk[i]; gBlk[i]=(bp(gRng)<BLK_P); int b=gUCell[i]; if(b<0) continue;
            if(gBlk[i]&&!was) gLS[b][i]-=BLK_DB;
            if(!gBlk[i]&&was) gLS[b][i]+=BLK_DB;
        }
    }

    std::vector<std::vector<int>> att(NUM_CELLS);
    for(int i=0;i<NUM_USERS;++i) if(gUCell[i]>=0) att[gUCell[i]].push_back(i);
    std::vector<Vector> newSched=gSched;

    for(int b=0;b<NUM_CELLS;++b){
        if(att[b].empty()) continue;
        int tgt=att[b][0]; double brs=-1e30;
        for(int i:att[b]){
            double sh=std::pow(10,gLS[b][i]/10), d=std::max(1.0,CalculateDistance(gBsPos[b],Pos(gUE.Get(i))));
            double r=DbmW(TX_DBM-PathLoss(d,FREQ))*ANT_G*sh; if(r>brs){ brs=r; tgt=i; }
        }
        Vector cur=Pos(gUE.Get(tgt)); double vx=gSpd[tgt]*std::cos(gDir[tgt]), vy=gSpd[tgt]*std::sin(gDir[tgt]);
        Vector stale(cur.x-vx*STALE,cur.y-vy*STALE,cur.z);

        int bai=BestAIRis(b,cur,gBsPos[b]);
        if(bai>=0){
            Vector pred=EKFPred(tgt,stale,vx,vy); int beam=gLBeam[b*AI_PC+bai%AI_PC];
            newSched[b]=gCTS[b][bai%AI_PC].offset(pred,gRisPos[b*RIS_PC+bai],beam);
        } else { newSched[b]=stale; }
    }
    gSched=newSched;

    double nW=DbmW(NOISE_DBM);
    for(int i=0;i<NUM_USERS;++i){
        int b=gUCell[i]; if(b<0) continue;
        double sigW=ComputePower(b,i,gSched[b],false), intW=0, bnbr=-1e30;
        for(int ib:gNear[b]){ double iW=ComputePower(ib,i,gSched[ib],true); intW+=iW; bnbr=std::max(bnbr,WDbm(iW)); }
        double sinrL=std::max(1e-9,sigW/(intW+nW)), sinrD=10*std::log10(sinrL), bwU=BW/std::max(1,(int)att[b].size());
        double tput=bwU*std::log2(1+sinrL/SGAP)/1e6; bool edge=(WDbm(sigW)-bnbr<3.0);

        int bai=BestAIRis(b,Pos(gUE.Get(i)),gBsPos[b]);
        if(bai>=0){ int idx=b*AI_PC+bai%AI_PC; gCTS[b][bai%AI_PC].reward(gLBeam[idx],sinrD); gLBeam[idx]=gCTS[b][bai%AI_PC].select(); }

        gST.sum_tp+=tput; gST.sum_si+=sinrD; gST.cnt++;
        if(sinrD<OUT_DB) gST.out++;
        if(edge){ gST.sum_edge+=tput; gST.edge_cnt++; }
        if(rec) gST.cdf.push_back(tput);
    }
    Simulator::Schedule(Seconds(DT),&Monitor);
}

void PrintResults(){
    long long N=std::max(1LL,gST.cnt); double atp=gST.sum_tp/N, asi=gST.sum_si/N;
    double outp=(double)gST.out/N*100, covp=100-outp, edgp=gST.edge_cnt>0?gST.sum_edge/gST.edge_cnt:0;
    double tcp_t=0; int tc=0;
    for(uint32_t i=0;i<gSink.GetN();++i){ auto sk=DynamicCast<PacketSink>(gSink.Get(i)); if(sk&&sk->GetTotalRx()>0){ tcp_t+=sk->GetTotalRx()*8.0/SIM_DUR/1e6; tc++; } }
    double tcp_avg=tc>0?tcp_t/tc:0;
    double r4g=20e6*std::log2(1+std::pow(10,12.0/10)/1.5)/1e6, r5g=100e6*std::log2(1+std::pow(10,18.0/10)/1.5)/1e6, rpb=250.0;

    std::cout<<"RESULT_CSV "<<std::fixed<<std::setprecision(3)<<CELL_RADIUS<<","<<atp<<","<<asi<<","<<covp<<","<<outp<<","<<edgp<<","<<tcp_avg<<","<<r4g<<","<<r5g<<","<<rpb<<"\n";
}

int main(int argc, char* argv[]){
    CommandLine cmd;
    cmd.AddValue("radius","Cell radius (m)",CELL_RADIUS);
    cmd.AddValue("users","Number of users",NUM_USERS);
    cmd.AddValue("time","Sim duration (s)",SIM_DUR);
    cmd.AddValue("fast","1=fast mode",FAST_MODE);
    cmd.AddValue("seed","RNG seed",SEED);
    cmd.AddValue("ris_elements","Number of RIS elements (N)",RIS_N);
    cmd.Parse(argc,argv);

    if(FAST_MODE){ NUM_CELLS=7; NUM_USERS=20; SIM_DUR=10; DT=0.05; }
    if(SEED>0){ RngSeedManager::SetSeed(SEED); RngSeedManager::SetRun(SEED); }
    else{ RngSeedManager::SetSeed(std::time(nullptr)); RngSeedManager::SetRun(rd_dev()); }
    Time::SetResolution(Time::NS);

    Config::SetDefault("ns3::TcpL4Protocol::SocketType",TypeIdValue(TcpCubic::GetTypeId()));
    Config::SetDefault("ns3::TcpSocket::SegmentSize",UintegerValue(1448));
    Config::SetDefault("ns3::TcpSocket::SndBufSize",UintegerValue(1<<24));
    Config::SetDefault("ns3::TcpSocket::RcvBufSize",UintegerValue(1<<24));
    Config::SetDefault("ns3::LteRlcUm::MaxTxBufferSize",UintegerValue(20*1024*1024));
    Config::SetDefault("ns3::LteRlcAm::MaxTxBufferSize",UintegerValue(20*1024*1024));

    // Must be calculated AFTER parameter parsing
    RIS_NX=RIS_NY=(int)std::sqrt(RIS_N); 
    WL=3e8/FREQ; NOISE_DBM=-174+10*std::log10(BW)+7; SIGMA_EL=(WL*WL)/(4*M_PI); UPA_BW=1.77/RIS_NX; TC=0.423/(0.5*(SPD_LO+SPD_HI)/WL);

    for(int d=1;d<=(int)(CELL_RADIUS*8);d+=5) PathLoss(d,FREQ);

    double cx=1000,cy=1000,r=CELL_RADIUS; gBsPos.push_back(Vector(cx,cy,35));
    if(NUM_CELLS>=7) for(int i=0;i<6;++i) gBsPos.push_back(Vector(cx+2*r*std::cos(i*M_PI/3),cy+2*r*std::sin(i*M_PI/3),35));
    if(NUM_CELLS==19) for(int i=0;i<12;++i) gBsPos.push_back(Vector(cx+4*r*std::cos(i*M_PI/6+M_PI/6),cy+4*r*std::sin(i*M_PI/6+M_PI/6),35));
    while((int)gBsPos.size()>NUM_CELLS) gBsPos.pop_back();

    auto bisN=[](Vector rp,Vector bs,Vector cov)->Vector{
        double ax=bs.x-rp.x,ay=bs.y-rp.y,da=std::sqrt(ax*ax+ay*ay), bx=cov.x-rp.x,by=cov.y-rp.y,db=std::sqrt(bx*bx+by*by);
        if(da<1e-6||db<1e-6) {
            return Vector(0,1,0);
        }
        double nx=ax/da+bx/db,ny=ay/da+by/db,nm=std::sqrt(nx*nx+ny*ny);
        
        if(nm<1e-6) {
            return Vector(0,1,0); 
        }
        return Vector(nx/nm,ny/nm,0);
    };

    for(int ci=0;ci<NUM_CELLS;++ci){
        Vector bs=gBsPos[ci];
        for(int k=0;k<3;++k){
            double pp=k*2*M_PI/3, pc=pp+2*M_PI/3, rx=bs.x+r*.85*std::cos(pp), ry=bs.y+r*.85*std::sin(pp); // Outer Ring
            gRisPos.push_back(Vector(rx,ry,15)); Vector cov(bs.x+r*.95*std::cos(pc),bs.y+r*.95*std::sin(pc),1.5);
            gRisN.push_back(bisN(Vector(rx,ry,15),bs,cov)); gRisT.push_back(RIS_AI); // Points INWARD
        }
        for(int k=0;k<3;++k){
            double pp=k*2*M_PI/3+M_PI/3, pc=k*2*M_PI/3, rx=bs.x+r*.40*std::cos(pp), ry=bs.y+r*.40*std::sin(pp); // Inner Ring
            gRisPos.push_back(Vector(rx,ry,12)); Vector cov(bs.x+r*.65*std::cos(pc),bs.y+r*.65*std::sin(pc),1.5);
            gRisN.push_back(bisN(Vector(rx,ry,12),bs,cov)); gRisT.push_back(RIS_STD); // Points OUTWARD
        }
    }

    gTow.Create(NUM_CELLS); gRis.Create(NUM_CELLS*RIS_PC); gUE.Create(NUM_USERS);
    MobilityHelper mob; Ptr<ListPositionAllocator> bA=CreateObject<ListPositionAllocator>(), rA=CreateObject<ListPositionAllocator>();
    
    for(auto& v:gBsPos) {
        bA->Add(v); 
    }
    for(auto& v:gRisPos) {
        rA->Add(v);
    }
    
    mob.SetPositionAllocator(bA); mob.SetMobilityModel("ns3::ConstantPositionMobilityModel"); mob.Install(gTow);
    mob.SetPositionAllocator(rA); mob.SetMobilityModel("ns3::ConstantPositionMobilityModel"); mob.Install(gRis);

    std::uniform_real_distribution<double> d_r(0,r*.92),a_r(0,2*M_PI),uS(SPD_LO,SPD_HI),uT(1,4); Ptr<ListPositionAllocator> uA=CreateObject<ListPositionAllocator>();
    for(int i=0;i<NUM_USERS;++i){ int cell=i%NUM_CELLS; uA->Add(Vector(gBsPos[cell].x+d_r(gRng)*std::cos(a_r(gRng)),gBsPos[cell].y+d_r(gRng)*std::sin(a_r(gRng)),1.5)); gSpd.push_back(uS(gRng)); gDir.push_back(a_r(gRng)); gDirT.push_back(uT(gRng)); }
    
    // Dynamic Scaling: Prevents segfault by pushing bounds far beyond the outer tier of cells
    mob.SetPositionAllocator(uA); 
    std::string sp="ns3::UniformRandomVariable[Min="+std::to_string(SPD_LO)+"|Max="+std::to_string(SPD_HI)+"]";
    double bound_max = cx + 5.0 * CELL_RADIUS; 
    mob.SetMobilityModel("ns3::RandomWalk2dMobilityModel",
        "Bounds", RectangleValue(Rectangle(-1000, bound_max, -1000, bound_max)),
        "Speed", StringValue(sp), "Mode", StringValue("Time"), "Time", StringValue("4s"));
    mob.Install(gUE);

    gEKF.assign(NUM_USERS,EKF()); gCTS.assign(NUM_CELLS,std::vector<CTS>(AI_PC,CTS(16,0.985))); gLBeam.assign(NUM_CELLS*AI_PC,0); gSVC.resize(NUM_USERS); gLPos.assign(NUM_USERS,Vector(0,0,0));
    for(int i=0;i<NUM_USERS;++i) gSVC[i]=MakeSV(50);
    gUCell.assign(NUM_USERS,-1); gBlk.assign(NUM_USERS,false); gEdge.assign(NUM_CELLS,false); gSched.assign(NUM_CELLS,Vector(0,0,0)); gLS.assign(NUM_CELLS,std::vector<double>(NUM_USERS,0)); gRS.assign(NUM_CELLS,std::vector<double>(NUM_USERS,0));
    std::normal_distribution<double> ndsh(0,4); for(int b=0;b<NUM_CELLS;++b) for(int i=0;i<NUM_USERS;++i){ gLS[b][i]=ndsh(gRng); gRS[b][i]=ndsh(gRng); }

    double afd=.5*(SPD_LO+SPD_HI)/WL; gFDir.assign(NUM_CELLS,std::vector<Jakes*>(NUM_USERS)); gFR1.assign(NUM_CELLS,std::vector<Jakes*>(RIS_PC)); gFR2.assign(NUM_CELLS,std::vector<Jakes*>(NUM_USERS)); gSD.assign(NUM_CELLS,std::vector<cd>(NUM_USERS,{1,0})); gSR1.assign(NUM_CELLS,std::vector<cd>(RIS_PC,{1,0})); gSR2.assign(NUM_CELLS,std::vector<cd>(NUM_USERS,{1,0}));
    for(int b=0;b<NUM_CELLS;++b){ for(int k=0;k<RIS_PC;++k) gFR1[b][k]=new Jakes(afd); for(int u=0;u<NUM_USERS;++u){ gFDir[b][u]=new Jakes(gSpd[u]/WL); gFR2[b][u]=new Jakes(gSpd[u]/WL); } }
    for(int i=0;i<NUM_USERS;++i){ Vector up=Pos(gUE.Get(i)); gLPos[i]=up; double best=-1e30; int bc=0; for(int b=0;b<NUM_CELLS;++b){ double d=std::max(1.0,CalculateDistance(gBsPos[b],up)); double rsrp=(TX_DBM-PathLoss(d,FREQ))+gLS[b][i]; if(rsrp>best){ best=rsrp; bc=b; } } gUCell[i]=bc; gSched[bc]=up; }
    BuildNear();

    Ptr<LteHelper> lte=CreateObject<LteHelper>(); Ptr<PointToPointEpcHelper> epc=CreateObject<PointToPointEpcHelper>();
    lte->SetEpcHelper(epc); lte->SetPathlossModelType(TypeId::LookupByName("ns3::Ris6gPropLoss")); lte->SetSchedulerType("ns3::PfFfMacScheduler"); lte->SetHandoverAlgorithmType("ns3::NoOpHandoverAlgorithm"); lte->SetEnbDeviceAttribute("DlBandwidth",UintegerValue(100)); lte->SetEnbDeviceAttribute("UlBandwidth",UintegerValue(100));
    NodeContainer rH; rH.Create(1); InternetStackHelper inet; inet.Install(rH);
    Ptr<Node> pgw=epc->GetPgwNode(); PointToPointHelper p2p; p2p.SetDeviceAttribute("DataRate",StringValue("10000Mbps")); p2p.SetChannelAttribute("Delay",StringValue("1ms")); NetDeviceContainer bh=p2p.Install(pgw,rH.Get(0)); Ipv4AddressHelper ipv4; ipv4.SetBase("1.0.0.0","255.0.0.0"); ipv4.Assign(bh);
    Ipv4StaticRoutingHelper rH2; rH2.GetStaticRouting(rH.Get(0)->GetObject<Ipv4>())->AddNetworkRouteTo(Ipv4Address("7.0.0.0"),Ipv4Mask("255.0.0.0"),1);
    NetDeviceContainer enbD=lte->InstallEnbDevice(gTow), ueD=lte->InstallUeDevice(gUE); inet.Install(gUE); Ipv4InterfaceContainer ueIp=epc->AssignUeIpv4Address(NetDeviceContainer(ueD));
    for(uint32_t u=0;u<gUE.GetN();++u) rH2.GetStaticRouting(gUE.Get(u)->GetObject<Ipv4>())->SetDefaultRoute(epc->GetUeDefaultGatewayAddress(),1);
    for(uint32_t u=0;u<gUE.GetN();++u) lte->Attach(ueD.Get(u),enbD.Get(std::max(0,std::min(NUM_CELLS-1,gUCell[u]))));
    uint16_t pt=1234;
    for(uint32_t u=0;u<gUE.GetN();++u){
        PacketSinkHelper sk("ns3::TcpSocketFactory",InetSocketAddress(Ipv4Address::GetAny(),pt+u)); gSink.Add(sk.Install(gUE.Get(u)));
        BulkSendHelper bs2("ns3::TcpSocketFactory",InetSocketAddress(ueIp.GetAddress(u),pt+u)); bs2.SetAttribute("MaxBytes",UintegerValue(0)); bs2.SetAttribute("SendSize",UintegerValue(1448)); bs2.Install(rH.Get(0));
    }
    gSink.Start(Seconds(0.5)); gSink.Stop(Seconds(SIM_DUR));
    FlowMonitorHelper fm; fm.InstallAll();

    Simulator::Schedule(Seconds(DT), &Monitor);
    Simulator::Schedule(Seconds(SIM_DUR), &PrintResults);
    Simulator::Schedule(Seconds(5.0), &CollectGp);
    Simulator::Stop(Seconds(SIM_DUR+0.01));
    Simulator::Run();
    Simulator::Destroy();
    return 0;
}

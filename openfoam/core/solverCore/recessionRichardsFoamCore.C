/* Independent rectangular-slab Richards verification solver, OpenFOAM Foundation 7.
   Modified Picard: Celia et al. 1990, doi:10.1029/WR026i007p01483.
   R7 physical model: dimensional total head, excess storage, fixed reference region.
   SPDX-License-Identifier: GPL-3.0-or-later */
#include "fvCFD.H"
#include "Constitutive.H"
#include <fstream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <algorithm>
#include <utility>
using namespace Foam;

int main(int argc,char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    if (Pstream::parRun() || runTime.value()!=0)
        FatalErrorInFunction << "v0.1 supports serial fresh runs only" << exit(FatalError);
    IOdictionary props(IOobject("richardsProperties",runTime.constant(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE));
    const word model(props.lookup("model"));
    const recession::Mode mode = model=="linearGardner" ? recession::linearGardner : model=="Gardner" ? recession::Gardner : recession::VG;
    if(model!="linearGardner" && model!="Gardner" && model!="VG" && model!="linearVG") FatalErrorInFunction << "Unknown model " << model << exit(FatalError);
    const scalar L=readScalar(props.lookup("L")), Hs=readScalar(props.lookup("Hs")), Hu=readScalar(props.lookup("Hu"));
    const scalar width=readScalar(props.lookup("width")), Kx=readScalar(props.lookup("Kx")), Kz=readScalar(props.lookup("Kz"));
    const scalar Ss=readScalar(props.lookup("Ss")), Sy=readScalar(props.lookup("Sy")), kappa=readScalar(props.lookup("kappa")), alpha=readScalar(props.lookup("alpha"));
    const scalar hTol=readScalar(props.lookup("headTolerance")), balanceTol=readScalar(props.lookup("balanceTolerance"));
    const label maxIter=readLabel(props.lookup("maxPicard"));
    const List<scalarList> pulses(props.lookup("pulses")); // legacy two-half pulses
    const List<scalarList> bands(props.lookup("bandPulses")); // t0,t1,x0,x1,rate in SI
    forAll(bands,j) {
        const scalarList& b=bands[j];
        if(b.size()!=5 || b[0]<0 || b[1]<=b[0] || b[2]<0 || b[3]>L || b[3]<=b[2] || b[4]<0)
            FatalErrorInFunction << "Invalid bandPulses entry " << j << exit(FatalError);
    }
    if (!(L>0 && Hs>0 && Hu>0 && width>0 && Kx>0 && Kz>0 && Ss>0 && Sy>0 && kappa>0 && alpha>0 && hTol>0 && balanceTol>0 && maxIter>0))
        FatalErrorInFunction << "Invalid physical/iteration controls" << exit(FatalError);
    forAll(pulses,j) if(pulses[j].size()!=4 || pulses[j][0]<0 || pulses[j][1]<=pulses[j][0] || pulses[j][2]<0 || pulses[j][3]<0)
        FatalErrorInFunction << "Invalid pulse " << j << exit(FatalError);
    const recession::Law law(mode,Ss,Sy,kappa,alpha,Hu);
    const label top=mesh.boundaryMesh().findPatchID("top"), river=mesh.boundaryMesh().findPatchID("river");
    if(top<0 || river<0) FatalErrorInFunction << "top and river patches required" << exit(FatalError);
    volScalarField h(IOobject("h",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::AUTO_WRITE),mesh);
    if(h.dimensions()!=dimLength || h.boundaryField()[river].type()!="fixedValue" || h.boundaryField()[top].type()!="zeroGradient")
        FatalErrorInFunction << "h must be total head [m], river fixedValue, top zeroGradient (prescribed face input handled explicitly)" << exit(FatalError);
    const scalarField& vol=mesh.V();
    const vectorField& C=mesh.C().primitiveField();
    const vectorField& points=mesh.points();
    const labelListList& cp=mesh.cellPoints();
    scalarField lo(mesh.nCells()),hi(mesh.nCells()),kr(mesh.nCells()),kr0(mesh.nCells());
    const scalar geomTol=1e-10*max(L,Hs+Hu); // geometry roundoff allowance, in m
    forAll(lo,i){
        lo[i]=points[cp[i][0]].z(); hi[i]=lo[i];
        forAll(cp[i],j){scalar z=points[cp[i][j]].z(); lo[i]=min(lo[i],z);hi[i]=max(hi[i],z);}
        if(hi[i]<=lo[i] || (lo[i]<-geomTol && hi[i]>geomTol)) FatalErrorInFunction << "Mesh must align with reference z=0" << exit(FatalError);
        kr0[i]=law.conductivity(0,lo[i],hi[i]);
    }
    // Analytic lowest mode for a numerical verification case, not a reachable recharge state.
    if(props.found("eigenLambda")) {
        if(mode!=recession::linearGardner) FatalErrorInFunction << "Eigenmode requires linearGardner" << exit(FatalError);
        const scalar lam=readScalar(props.lookup("eigenLambda")), amp=readScalar(props.lookup("eigenAmplitude"));
        const scalar pi=std::acos(-1.0), k=pi/2, A=Kz/Kx*sqr(L/Hs), gam=kappa*Hs/2, eta=Hu/Hs;
        const scalar a=(k*k-lam)/A, b=gam*gam+(k*k-Sy*kappa/Ss*lam)/A;
        auto shape=[](scalar a,scalar r,scalar g)->scalar {
            scalar c=1,s=r;
            if(a>0){scalar v=std::sqrt(a);c=std::cosh(v*r);s=std::sinh(v*r)/v;}
            else if(a<0){scalar v=std::sqrt(-a);c=std::cos(v*r);s=std::sin(v*r)/v;}
            return std::exp(-g*r)*(c+g*s);
        };
        forAll(h,i){scalar Z=C[i].z()/Hs;scalar f=Z<=0?shape(a,Z+1,0)/shape(a,1,0):shape(b,eta-Z,gam)/shape(b,eta,gam);h[i]=Hs*amp*std::cos(k*C[i].x()/L)*f;}
    }
    h.correctBoundaryConditions();
    volScalarField w(IOobject("w",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::AUTO_WRITE),mesh,dimensionedScalar("zero",dimless,0));
    volScalarField cap(IOobject("capacity",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),mesh,dimensionedScalar("zero",dimless/dimLength,0));
    volScalarField wOld(IOobject("wOld",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),w);
    volScalarField hIter(IOobject("hIter",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),h);
    volScalarField src(IOobject("rechargeSource",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),mesh,dimensionedScalar("zero",dimless/dimTime,0));
    surfaceScalarField Df(IOobject("Df",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),mesh,dimensionedScalar("zero",dimLength/dimTime,0));
    surfaceScalarField phi(IOobject("phi",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::AUTO_WRITE),mesh,dimensionedScalar("zero",dimVolume/dimTime,0));
    scalarField input(top>=0?mesh.boundary()[top].size():0,0);
    const labelUList& own=mesh.owner(); const labelUList& nei=mesh.neighbour();
    const vectorField& cf=mesh.Cf().primitiveField();
    const vectorField& sf=mesh.Sf().primitiveField();
    auto normalK=[&](const vector& s)->scalar {
        const vector n=s/mag(s);
        if(mag(n.y())>1e-10 || min(mag(n.x()),mag(n.z()))>1e-10) FatalErrorInFunction << "Only orthogonal x-z faces supported" << exit(FatalError);
        return Kx*sqr(n.x())+Kz*sqr(n.z());
    };
    auto update=[&](){
        forAll(kr,i){
            if(model=="linearVG") { cap[i]=law.capacity(0,lo[i],hi[i]); w[i]=cap[i]*h[i]; kr[i]=kr0[i]; }
            else { w[i]=law.storage(h[i],lo[i],hi[i]); cap[i]=law.capacity(h[i],lo[i],hi[i]); kr[i]=law.conductivity(h[i],lo[i],hi[i]); }
            if(!std::isfinite(w[i]) || !std::isfinite(cap[i]) || !std::isfinite(kr[i]) || cap[i]<=0 || kr[i]<=0)
                FatalErrorInFunction << "Invalid constitutive state in cell " << i << exit(FatalError);
        }
        forAll(nei,f){const label i=own[f],j=nei[f];const scalar a=mag(cf[f]-C[i]),b=mag(cf[f]-C[j]);Df[f]=normalK(sf[f])*(a+b)/(a/kr[i]+b/kr[j]);}
        forAll(mesh.boundary(),p){
            if(mesh.boundary()[p].type()=="empty") continue;
            const labelUList& fc=mesh.boundary()[p].faceCells();
            forAll(fc,f){const label i=fc[f]; Df.boundaryFieldRef()[p][f]=normalK(mesh.Sf().boundaryField()[p][f])*(p==river?0.5*(kr[i]+kr0[i]):kr[i]);}
        }
        h.correctBoundaryConditions();
        phi = -Df*fvc::snGrad(h)*mesh.magSf();
        // Top source in the matrix is exactly equivalent to this prescribed Neumann face flux.
        forAll(input,f) phi.boundaryFieldRef()[top][f]=-input[f];
    };
    const scalar sScale=Ss*L*Hs*Hs*width, qScale=Kx*Hs*Hs/L*width;
    scalar cumulativeIn=0,cumulativeOut=0, initialStorage=0;
    std::ofstream out("observables.csv"); out<<std::setprecision(17);
    out<<"time_s,T,Q,S,F,V_upper,V_face,Qin,cumulative_in,cumulative_out,mass_defect,residual_L1_m3s,head_change_m,picard,P03,P07,S_up,D03,Xstorage,I2_upper\n";
    auto inventory=[&](){scalar sum=0;forAll(w,i) sum+=w[i]*vol[i];return sum;};
    // Pure observation diagnostics, no feedback into the matrix or acceptance.
    // Select two adjacent horizontal column centres on each side of requested x.
    typedef std::pair<scalar,label> Indexed;
    std::vector<Indexed> interfaceFaces;
    forAll(nei,f) if(mag(cf[f].z())<=geomTol && mag(sf[f].z())>0)
        interfaceFaces.push_back(Indexed(cf[f].x(),f));
    std::sort(interfaceFaces.begin(),interfaceFaces.end());
    // At z=-Hs/2, interpolate between bracketing centres separately for each x.
    scalarField depthValues(interfaceFaces.size(),0);
    labelList depthLo(interfaceFaces.size(),-1),depthHi(interfaceFaces.size(),-1);
    for (label k=0;k<label(interfaceFaces.size());++k) {
        const scalar x=interfaceFaces[k].first;
        forAll(C,i) if(mag(C[i].x()-x)<=geomTol) {
            if(C[i].z()<=-Hs/2 && (depthLo[k]<0 || C[i].z()>C[depthLo[k]].z())) depthLo[k]=i;
            if(C[i].z()>=-Hs/2 && (depthHi[k]<0 || C[i].z()<C[depthHi[k]].z())) depthHi[k]=i;
        }
        if(depthLo[k]<0 || depthHi[k]<0) FatalErrorInFunction << "Missing depth observation bracket" << exit(FatalError);
    }
    auto pointAt=[&](const scalarField& vals,scalar x)->scalar {
        if(interfaceFaces.size()<2 || x<interfaceFaces.front().first || x>interfaceFaces.back().first)
            FatalErrorInFunction << "Observation outside column-centre support" << exit(FatalError);
        for(label k=1;k<label(interfaceFaces.size());++k) if(x<=interfaceFaces[k].first) {
            scalar f=(x-interfaceFaces[k-1].first)/(interfaceFaces[k].first-interfaceFaces[k-1].first);
            return (1-f)*vals[k-1]+f*vals[k];
        }
        return vals.last();
    };
    auto writeRow=[&](scalar resid,scalar dh,label n){
        scalar F=0,V=0,Vface=0,area=0,areaFace=0;
        forAll(w,i){if(hi[i]<=geomTol)F+=w[i]*vol[i];if(mag(lo[i])<=geomTol && hi[i]>geomTol){const scalar a=vol[i]/(hi[i]-lo[i]);V+=h[i]*a;area+=a;}}
        forAll(nei,f){if(mag(cf[f].z())<=geomTol && mag(sf[f].z())>0){label i=own[f],j=nei[f];scalar a=mag(cf[f]-C[i])/kr[i],b=mag(cf[f]-C[j])/kr[j];Vface+=(b*h[i]+a*h[j])/(a+b)*mag(sf[f]);areaFace+=mag(sf[f]);}}
        if(area<=0 || areaFace<=0) FatalErrorInFunction << "Reference interface faces missing" << exit(FatalError);
        scalar Sup=0,Xstorage=0,I2=0;
        forAll(w,i) {
            if(C[i].x()<L/2) Sup+=w[i]*vol[i];
            Xstorage+=C[i].x()/L*w[i]*vol[i];
            if(mag(lo[i])<=geomTol && hi[i]>geomTol) I2+=sqr(h[i]/Hs)*vol[i]/(hi[i]-lo[i]);
        }
        scalarField trace(interfaceFaces.size(),0);
        for(label k=0;k<label(interfaceFaces.size());++k) {
            label f=interfaceFaces[k].second,i=own[f],j=nei[f];
            scalar a=mag(cf[f]-C[i])/kr[i],b=mag(cf[f]-C[j])/kr[j];
            trace[k]=(b*h[i]+a*h[j])/(a+b);
            label il=depthLo[k],ih=depthHi[k];
            if(il==ih) depthValues[k]=h[il];
            else {
                scalar fz=(-Hs/2-C[il].z())/(C[ih].z()-C[il].z());
                depthValues[k]=(1-fz)*h[il]+fz*h[ih];
            }
        }
        const scalar P03=pointAt(trace,.3*L)/Hs, P07=pointAt(trace,.7*L)/Hs;
        const scalar D03=pointAt(depthValues,.3*L)/Hs-P03;
        const scalar Q=sum(phi.boundaryField()[river]), I=sum(input), S=inventory();
        out<<runTime.value()<<','<<runTime.value()*Kx/(Ss*L*L)<<','<<Q/qScale<<','<<S/sScale<<','<<F/sScale<<','<<V/(L*width*Hs)<<','<<Vface/(L*width*Hs)<<','<<I/qScale<<','<<cumulativeIn/sScale<<','<<cumulativeOut/sScale<<','<<(S-initialStorage+cumulativeOut-cumulativeIn)/sScale<<','<<resid<<','<<dh<<','<<n<<','<<P03<<','<<P07<<','<<Sup/sScale<<','<<D03<<','<<Xstorage/sScale<<','<<I2/(L*width)<<'\n';out.flush();
    };
    update();initialStorage=inventory();writeRow(0,0,0);
    const scalar nominalDt=runTime.deltaTValue();
    while(runTime.run()){
        const scalar t0=runTime.value(); const scalar step=min(nominalDt,runTime.endTime().value()-t0);
        if(step<=0)break;
        runTime.setDeltaT(step); ++runTime;
        const dimensionedScalar dt("dt",dimTime,step);
        wOld=w;src=dimensionedScalar("zero",dimless/dimTime,0);input=0;
        const labelUList& fc=mesh.boundary()[top].faceCells();
        forAll(fc,f){scalar rate=0;const scalar x=mesh.Cf().boundaryField()[top][f].x();
            forAll(pulses,j){const scalarList& p=pulses[j];scalar overlap=max(scalar(0),min(t0+step,p[1])-max(t0,p[0]));rate+=overlap/step*(x<L/2?p[2]:p[3]);}
            // Face-area fraction of each horizontal recharge interval.
            const scalar dx=mesh.magSf().boundaryField()[top][f]/width;
            forAll(bands,j) {
                const scalarList& b=bands[j];
                const scalar overlap=max(scalar(0),min(t0+step,b[1])-max(t0,b[0]));
                const scalar spatial=max(scalar(0),min(x+dx/2,b[3])-max(x-dx/2,b[2]));
                rate+=overlap/step*spatial/dx*b[4];
            }
            input[f]=rate*mesh.magSf().boundaryField()[top][f];src[fc[f]]+=input[f]/vol[fc[f]];
        }
        update();scalar resid=0,dh=0;label it=0;bool converged=false;
        for(it=1;it<=maxIter;++it){
            hIter=h;
            fvScalarMatrix eqn(fvm::Sp(cap/dt,h)-fvm::laplacian(Df,h)==(cap*hIter-(w-wOld))/dt+src);
            eqn.solve();update();
            tmp<volScalarField> tr=fvc::div(phi);const scalarField& div=tr().primitiveField();resid=0;dh=0;
            forAll(w,i){resid+=mag((w[i]-wOld[i])/step+div[i])*vol[i];dh=max(dh,mag(h[i]-hIter[i]));}
            if(!std::isfinite(resid)||!std::isfinite(dh)) FatalErrorInFunction << "Nonfinite residual" << exit(FatalError);
            if(resid<=balanceTol && dh<=hTol){converged=true;break;}
        }
        if(!converged) FatalErrorInFunction << "No accepted state at t=" << runTime.value() << ": fixed dt Picard did not converge; residual="<<resid<<" dh="<<dh<<". Refine dt/solver controls." << exit(FatalError);
        cumulativeIn+=step*sum(input); cumulativeOut+=step*sum(phi.boundaryField()[river]);
        writeRow(resid,dh,it);runTime.write();
        Info<<"Time="<<runTime.value()<<" Picard="<<it<<" residual L1="<<resid<<nl;
    }
    Info<<"End"<<endl;return 0;
}

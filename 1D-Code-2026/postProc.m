function [errorL2,errorH1,figSolution,figDerivee]=postProc(nEls,nodes,connect,elDof,dFreedom, ...
    pDeg,pType,u,loadCase,T,rhoG,t,degree,showPlots)

if nargin<14
    showPlots=true;
end
figSolution=[];
figDerivee=[];

for ne=1:nEls
    for i=1:elDof(ne)
        c=dFreedom(ne,i);
        uL(ne,i)=u(c);
    end
end

[xiQ,wQ]=gQuad;
nQ=5;
errorL2Squared=0;
errorDerivativeSquared=0;
xPlot=[];
uPlot=[];
duPlot=[];
for ne=1:nEls
    nx=21;
    x1=nodes(connect(ne,1));
    x2=nodes(connect(ne,2));
    h=x2-x1;
    jac=h/2;
    x=linspace(x1,x2,nx);
    xi=linspace(-1,1,nx);
    uElement=zeros(nx,1);
    duElement=zeros(nx,1);
    if showPlots
        for j=1:nx
            [N,dN]=shape(xi(j),ne,pDeg,pType);
            dN=dN/jac;
            for i=1:elDof(ne)
                uElement(j)=uElement(j)+N(i)*uL(ne,i);
                duElement(j)=duElement(j)+dN(i)*uL(ne,i);
            end
        end
        xPlot=[xPlot,x];
        uPlot=[uPlot,uElement'];
        duPlot=[duPlot,duElement'];
    end

    if loadCase=='d'
        nQ=10;
        z1=x1^(1/4);
        z2=x2^(1/4);
        jacZ=(z2-z1)/2;
    else
        nQ=5;
    end
    for l=1:nQ
        if loadCase=='d'
            z=jacZ*xiQ(l,nQ)+(z1+z2)/2;
            xq=z^4;
            xiQp=(xq-(x1+x2)/2)/jac;
            weight=wQ(l,nQ)*4*z^3*jacZ;
        else
            xiQp=xiQ(l,nQ);
            xq=h/2*xiQp+(x1+x2)/2;
            weight=wQ(l,nQ)*jac;
        end
        [N,dN]=shape(xiQp,ne,pDeg,pType);
        dN=dN/jac;
        uh=N*uL(ne,:)';
        duh=dN*uL(ne,:)';
        [~,~,~,~,uExact,duExact]=evals(xq,loadCase,T,rhoG,t);
        errorL2Squared=errorL2Squared ...
            +weight*(uExact-uh)^2;
        errorDerivativeSquared=errorDerivativeSquared ...
            +weight*(duExact-duh)^2;
    end
end

errorL2=sqrt(errorL2Squared);
errorH1=sqrt(errorL2Squared+errorDerivativeSquared);
if ~showPlots
    return
end
xExact=linspace(nodes(1),nodes(end),501);
[~,~,~,~,uExact,duExact]=evals(xExact,loadCase,T,rhoG,t);

figSolution=figure('Name',sprintf('Cas %s - solution, degre %d',loadCase,degree));
plot(xPlot,uPlot,'b-',xExact,uExact,'k--','LineWidth',1.2)
grid on
xlabel('x')
ylabel('u')
title(sprintf('Solution, degre %d',degree))
legend('u_h','u exacte','Location','best')

figDerivee=figure('Name',sprintf('Cas %s - derivee, degre %d',loadCase,degree));
plot(xPlot,duPlot,'b-',xExact,duExact,'k--','LineWidth',1.2)
grid on
xlabel('x')
ylabel('du/dx')
title(sprintf('Derivee, degre %d',degree))
legend('u_h''','u'' exacte','Location','best')
end

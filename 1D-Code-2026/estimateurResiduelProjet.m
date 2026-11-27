function [eta,etaElements]=estimateurResiduelProjet(nodes,connect,dFreedom,u,epsilon)
% Estimateur residuel P1 pour -epsilon*u'' + u' = 1.

if epsilon<=0
    error('Le coefficient de diffusion epsilon doit etre strictement positif.')
end

nEls=size(connect,1);
slopes=zeros(nEls,1);
etaElements=zeros(nEls,1);
for e=1:nEls
    leftDof=dFreedom(e,1);
    rightDof=dFreedom(e,2);
    h=nodes(connect(e,2))-nodes(connect(e,1));
    slopes(e)=(u(rightDof)-u(leftDof))/h;

    residual=1-slopes(e);
    etaElements(e)=h^3/epsilon*residual^2;
end

for i=1:nEls-1
    hLeft=nodes(connect(i,2))-nodes(connect(i,1));
    hRight=nodes(connect(i+1,2))-nodes(connect(i+1,1));
    hFace=min(hLeft,hRight);
    fluxJump=epsilon*(slopes(i+1)-slopes(i));
    jumpContribution=hFace/epsilon*fluxJump^2;
    etaElements(i)=etaElements(i)+jumpContribution/2;
    etaElements(i+1)=etaElements(i+1)+jumpContribution/2;
end

eta=sqrt(sum(etaElements));
end

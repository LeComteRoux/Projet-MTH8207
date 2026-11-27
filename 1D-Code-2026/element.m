function [K,F]=element(nEls,nodes,connect,xiQ,wQ,pDeg,pType,elDof,dFreedom,loadCase,T,rhoG,t)
%build element matrices k & f, then K & F

m=max(max(dFreedom));

K=zeros(m);
F=zeros(m,1);
for ne=1:nEls
   x1=nodes(connect(ne,1));
   x2=nodes(connect(ne,2));
   h=x2-x1;
   jac=h/2;
   nQ=5;
   kEl=zeros(elDof(ne));
   fEl=zeros(elDof(ne),1);
   for l=1:nQ
       xi=xiQ(l,nQ);
       wq=wQ(l,nQ);
       xq=h/2*xi+(x1+x2)/2;   %global coordinate of xi
       [N,dN]=shape(xi,ne,pDeg,pType);
       dN=dN/jac;
       [kQ,cQ,bQ,fQ]=evals(xq,loadCase,T,rhoG,t);
       for i=1:elDof(ne)
           if loadCase~='d'
               fEl(i)=fEl(i)+wq*fQ*N(i)*jac;   %sum element f
           end
           for j=1:elDof(ne)
               kEl(i,j)=kEl(i,j)+wq*kQ*dN(j)*dN(i)*jac;
               kEl(i,j)=kEl(i,j)+wq*cQ*dN(j)*N(i)*jac;
               kEl(i,j)=kEl(i,j)+wq*bQ*N(j)*N(i)*jac;
           end
       end
   end

   if loadCase=='d'
       % x=z^4 removes the singularity from f(x) dx.
       z1=x1^(1/4);
       z2=x2^(1/4);
       jacZ=(z2-z1)/2;
       for l=1:10
           z=jacZ*xiQ(l,10)+(z1+z2)/2;
           xq=z^4;
           xi=(xq-(x1+x2)/2)/jac;
           [N,~]=shape(xi,ne,pDeg,pType);
           fEl=fEl+wQ(l,10)*(21/4)*z^2*N'*jacZ;
       end
   end

   for i=1:elDof(ne)    %build global matrices K and F
       ci=dFreedom(ne,i);
       F(ci)=F(ci)+fEl(i);
       for j=1:elDof(ne)
           cj=dFreedom(ne,j);
           K(ci,cj)=K(ci,cj)+kEl(i,j);
       end
   end
end

if loadCase=='b'
    x0=0.2;
    [distance,pointNode]=min(abs(nodes-x0));
    if distance>100*eps(max(1,abs(x0)))
        error('Le point x0=0.2 doit etre un noeud du maillage.')
    end
    F(pointNode)=F(pointNode)-20;
end
end
   
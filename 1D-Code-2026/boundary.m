function [K,F]=boundary(nB,bEls,bPts,bType,dFreedom,K,F,t)

m=max(max(dFreedom));
Kbc=K;
Fbc=F;

u0=zeros(m,1);

for nb=1:nB
    be=bEls(nb);
    bp=bPts(nb);
    bt=bType(nb);
    c=dFreedom(be,bp);

    if bt==1            %Dirichlet
        Fbc=Fbc-K*u0;
        Fbc(c)=u0(c);
        Kbc(c,:)=0;
        Kbc(:,c)=0;
        Kbc(c,c)=1;
    end
    
    if bt==2            %Neumann
        Fbc(c)=Fbc(c)+t;
    end
   
end
K=Kbc;
F=Fbc;

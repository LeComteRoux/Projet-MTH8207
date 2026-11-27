function [kQ,cQ,bQ,fQ,uExact,duExact]=evals(xq,loadCase,T,rhoG,t)
kQ=T;
cQ=0;
bQ=0;
f0=20;
fQ=-rhoG;

switch loadCase
    case 'a'
        uExact=((t-rhoG)*xq+rhoG*xq.^2/2)/T;
        duExact=(t-rhoG+rhoG*xq)/T;
    case 'b'
        x0=0.2;
        uExact=((t-rhoG-f0)*xq+rhoG*xq.^2/2 ...
            +f0*max(xq-x0,0))/T;
        duExact=(t-rhoG-f0+rhoG*xq+f0*(xq>=x0))/T;
    case 'c'
        x1=0.2;
        x2=0.8;
        f0=500;
        fQ=-rhoG-f0*xq.^2.*(xq>=x1 & xq<=x2);
        y=min(max(xq,x1),x2);
        slopeOffset=(t-rhoG-f0*(x2^3-x1^3)/3)/T;
        forceSlope=f0*(y.^3-x1^3).*(xq>x1)/(3*T);
        forceDisplacement=f0*((y.^4-x1^4)/12 ...
            -x1^3*(y-x1)/3).*(xq>x1)/T;
        forceDisplacement=forceDisplacement ...
            +f0*(x2^3-x1^3)*(xq-x2).*(xq>x2)/(3*T);
        uExact=rhoG*xq.^2/(2*T)+slopeOffset*xq+forceDisplacement;
        duExact=rhoG*xq/T+slopeOffset+forceSlope;
    case 'd'
        fQ=(21/16)*xq.^(-1/4);
        uExact=((t+7/4)*xq-xq.^(7/4))/T;
        duExact=(t+7/4-(7/4)*xq.^(3/4))/T;
    case 'e'
        if T<=0
            error('Le coefficient de diffusion epsilon doit etre strictement positif.')
        end
        cQ=1;
        fQ=1;
        denominator=-expm1(-1/T);
        layer=exp((xq-1)/T);
        uExact=xq-layer.*(-expm1(-xq/T))/denominator;
        duExact=1-layer./(T*denominator);
    otherwise
        error('Cas de chargement inconnu : %s.',loadCase)
end
end

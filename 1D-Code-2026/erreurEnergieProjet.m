function errorEnergy=erreurEnergieProjet(nodes,connect,dFreedom,u,epsilon)
% Erreur exacte dans la norme sqrt(int epsilon*|u'-uh'|^2 dx).

if epsilon<=0
    error('Le coefficient de diffusion epsilon doit etre strictement positif.')
end

amplitude=1/(epsilon*(-expm1(-1/epsilon)));
errorSquared=0;
for e=1:size(connect,1)
    leftDof=dFreedom(e,1);
    rightDof=dFreedom(e,2);
    a=nodes(connect(e,1));
    b=nodes(connect(e,2));
    h=b-a;
    slope=(u(rightDof)-u(leftDof))/h;
    constant=1-slope;

    expAtRight=exp((b-1)/epsilon);
    i1=epsilon*expAtRight*(-expm1(-h/epsilon));
    i2=epsilon/2*expAtRight^2*(-expm1(-2*h/epsilon));
    terms=[epsilon*constant^2*h, ...
        -2*epsilon*constant*amplitude*i1, ...
        epsilon*amplitude^2*i2];
    contribution=sum(terms);
    roundoffTolerance=100*eps(max(1,sum(abs(terms))));
    if contribution<0 && abs(contribution)<=roundoffTolerance
        contribution=0;
    elseif contribution<0
        error('Une contribution negative a l''erreur a ete obtenue sur l''element %d.',e)
    end
    errorSquared=errorSquared+contribution;
end

errorEnergy=sqrt(errorSquared);
end

function [nN,nodes,connect,nB,bEls,bPts]=mesh(xMin,xMax,nEls)
%inputs domain boundary points, # of elements; outputs # of nodes,
%their coordinates, connectivity matrix, # of boundary points

if isscalar(nEls)
    if nEls<1 || nEls~=floor(nEls)
        error('Le nombre d''elements doit etre un entier strictement positif.')
    end
    nodes=linspace(xMin,xMax,nEls+1)';
else
    nodes=nEls(:);
    tolerance=100*eps(max([1,abs(xMin),abs(xMax)]));
    if numel(nodes)<2 || any(~isfinite(nodes)) ...
            || abs(nodes(1)-xMin)>tolerance ...
            || abs(nodes(end)-xMax)>tolerance ...
            || any(diff(nodes)<=0)
        error('Les noeuds doivent etre strictement croissants et couvrir [xMin,xMax].')
    end
    nodes(1)=xMin;
    nodes(end)=xMax;
    nEls=numel(nodes)-1;
end
nN=numel(nodes);  %# of nodes
connect=zeros(nEls,2);  %init connectivity matrix
i=1;
for j=1:nEls
    connect(j,1)=i;
    i=i+1;
    connect(j,2)=i;
end

%boundary conditions
nB=2;               %# of boundary elements
bEls=zeros(2,1);    %boundary elements
bEls(1)=1;
bEls(2)=nEls;
bPts=zeros(2,1);  %boundary point nodes
bPts(1)=1;
bPts(2)=2;
end
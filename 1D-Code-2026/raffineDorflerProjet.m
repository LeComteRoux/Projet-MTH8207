function newNodes=raffineDorflerProjet(nodes,etaElements,theta)
% Bisection des elements marques selon le critere de Dorfler.

if theta<=0 || theta>1
    error('Le parametre theta doit appartenir a l''intervalle (0,1].')
end
if numel(etaElements)~=numel(nodes)-1 || any(~isfinite(etaElements)) ...
        || any(etaElements<0)
    error('Les indicateurs doivent etre finis, positifs et associes aux elements.')
end

total=sum(etaElements);
if total<=0
    error('L''estimateur global est nul : le maillage ne peut pas etre adapte.')
end

[~,order]=sort(etaElements(:),'descend');
marked=false(numel(etaElements),1);
accumulated=0;
for k=1:numel(order)
    marked(order(k))=true;
    accumulated=accumulated+etaElements(order(k));
    if accumulated>=theta*total
        break
    end
end

newNodes=zeros(numel(nodes)+sum(marked),1);
position=1;
newNodes(position)=nodes(1);
for e=1:numel(etaElements)
    if marked(e)
        position=position+1;
        newNodes(position)=(nodes(e)+nodes(e+1))/2;
    end
    position=position+1;
    newNodes(position)=nodes(e+1);
end
end

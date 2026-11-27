function [N,errorL2,errorH1,rates]=question3
% Uniform mesh convergence study for question 3.
T=10;
t=-35/2;
rhoG=0;
loadCase='d';
nElements=[4,8,16,32,64,128,256];
degrees=[1,2];
N=zeros(numel(nElements),numel(degrees));
errorL2=zeros(size(N));
errorH1=zeros(size(N));
rates=zeros(2,numel(degrees));
[xiQ,wQ]=gQuad;

for degree=degrees
    for k=1:numel(nElements)
        nEls=nElements(k);
        [~,nodes,connect,nB,bEls,bPts]=mesh(0,1,nEls);
        pDeg=degree*ones(nEls,1);
        pType=2*ones(nEls,1);
        [elDof,dFreedom]=dof(nEls,pDeg,connect);
        [K,F]=element(nEls,nodes,connect,xiQ,wQ,pDeg,pType, ...
            elDof,dFreedom,loadCase,T,rhoG,t);
        [K,F]=boundary(nB,bEls,bPts,[1;2],dFreedom,K,F,t);
        u=K\F;
        [errorL2(k,degree),errorH1(k,degree)]=postProc(nEls,nodes, ...
            connect,elDof,dFreedom,pDeg,pType,u,loadCase,T,rhoG,t,degree,false);
        N(k,degree)=max(dFreedom(:))-1;
        fprintf('p=%d, N=%d : L2 = %.9e, H1 = %.9e\n', ...
            degree,N(k,degree),errorL2(k,degree),errorH1(k,degree))
    end
    range=numel(nElements)-3:numel(nElements);
    fitL2=polyfit(log(N(range,degree)),log(errorL2(range,degree)),1);
    fitH1=polyfit(log(N(range,degree)),log(errorH1(range,degree)),1);
    rates(:,degree)=-[fitL2(1);fitH1(1)];
    fprintf('p=%d : taux L2 = %.4f, taux H1 = %.4f\n', ...
        degree,rates(1,degree),rates(2,degree))
end

graphDir=fullfile(fileparts(mfilename('fullpath')),'Graphiques');
if ~exist(graphDir,'dir')
    [ok,message]=mkdir(graphDir);
    if ~ok
        error('Impossible de creer le dossier des graphiques : %s',message)
    end
end
errors={errorL2,errorH1};
names={'L2','H1'};
for j=1:2
    fig=figure('Name',['Question 3 - convergence ',names{j}]);
    loglog(N(:,1),errors{j}(:,1),'o-',N(:,2),errors{j}(:,2),'s-', ...
        'LineWidth',1.2)
    grid on
    xlabel('Nombre de degres de liberte N')
    ylabel(['Erreur ',names{j}])
    title(['Convergence en norme ',names{j}])
    legend('p = 1','p = 2','Location','southwest')
    graphFile=fullfile(graphDir,['question3_convergence_',names{j},'.png']);
    tempPng=[tempname,'.png'];
    print(fig,tempPng,'-dpng','-r200')
    info=dir(tempPng);
    if isempty(info) || info.bytes==0
        error('Echec de la generation du graphique : %s',graphFile)
    end
    [ok,message]=movefile(tempPng,graphFile,'f');
    if ~ok
        error('Impossible d''enregistrer le graphique : %s',message)
    end
    fprintf('Graphique enregistre : %s\n',graphFile)
end
end

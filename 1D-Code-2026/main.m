 function main
clc
close all
xMin=0;
xMax=1;
 T=10;
 t=5;
 rhoG=10;
 loadCases={'a','b','c'};
 degrees=[1,2];
[xiQ,wQ]=gQuad;
graphDir=fullfile(fileparts(mfilename('fullpath')),'Graphiques');
if ~exist(graphDir,'dir')
    [ok,message]=mkdir(graphDir);
    if ~ok
        error('Impossible de creer le dossier des graphiques : %s',message)
    end
end

 for ic=1:numel(loadCases)
     loadCase=loadCases{ic};
     for degree=degrees
         nEls=10/degree;
         [~,nodes,connect,nB,bEls,bPts]=mesh(xMin,xMax,nEls);
         pDeg=degree*ones(nEls,1);
         pType=2*ones(nEls,1);
         [elDof,dFreedom]=dof(nEls,pDeg,connect);

         [K,F]=element(nEls,nodes,connect,xiQ,wQ,pDeg,pType, ...
             elDof,dFreedom,loadCase,T,rhoG,t);

         bType=[1;2];
         [K,F]=boundary(nB,bEls,bPts,bType,dFreedom,K,F,t);
         u=K\F;

         [errorL2,errorH1,figSolution,figDerivee]=postProc(nEls,nodes,connect,elDof, ...
             dFreedom,pDeg,pType,u,loadCase,T,rhoG,t,degree);
         fprintf('Cas %s, degre %d, %d elements : L2 = %.6e, H1 = %.6e\n', ...
             loadCase,degree,nEls,errorL2,errorH1)
         figures={figSolution,figDerivee};
         graphNames={'solution','derivee'};
         for ig=1:numel(figures)
             graphFile=fullfile(graphDir,sprintf('cas_%s_degre_%d_%s.png', ...
                 loadCase,degree,graphNames{ig}));
             tempPng=[tempname,'.png'];
             print(figures{ig},tempPng,'-dpng','-r200')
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
 end


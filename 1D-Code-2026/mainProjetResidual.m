function results=mainProjetResidual()
% Resout le probleme de couche limite et adapte le maillage par residus.

projectDirectory=fileparts(mfilename('fullpath'));
addpath(projectDirectory)

epsilons=[1e-1,1e-2,1e-3,1e-4];
theta=0.5;
nAdaptations=10;
initialNodes=[0;0.5;1];
results=struct('epsilon',{},'iteration',{},'elements',{},'dof',{}, ...
    'error',{},'eta',{},'hmin',{});
finalMeshes=cell(numel(epsilons),1);
row=0;
[xiQ,wQ]=gQuad;

for iEpsilon=1:numel(epsilons)
    epsilon=epsilons(iEpsilon);
    nodes=initialNodes;
    for iteration=0:nAdaptations
        [~,nodes,connect,nB,bEls,bPts]=mesh(0,1,nodes);
        nEls=size(connect,1);
        pDeg=ones(nEls,1);
        pType=2*ones(nEls,1);
        [elDof,dFreedom]=dof(nEls,pDeg,connect);

        [K,F]=element(nEls,nodes,connect,xiQ,wQ,pDeg,pType, ...
            elDof,dFreedom,'e',epsilon,0,0);
        [K,F]=boundary(nB,bEls,bPts,[1;1],dFreedom,K,F,0);
        u=K\F;

        [eta,etaElements]=estimateurResiduelProjet( ...
            nodes,connect,dFreedom,u,epsilon);
        errorEnergy=erreurEnergieProjet( ...
            nodes,connect,dFreedom,u,epsilon);
        row=row+1;
        results(row)=struct('epsilon',epsilon,'iteration',iteration, ...
            'elements',nEls,'dof',nEls-1,'error',errorEnergy, ...
            'eta',eta,'hmin',min(diff(nodes)));

        if iteration<nAdaptations
            nodes=raffineDorflerProjet(nodes,etaElements,theta);
        end
    end
    finalMeshes{iEpsilon}=nodes;
end

outputDirectory=fullfile(projectDirectory,'Graphiques');
if ~exist(outputDirectory,'dir')
    [ok,message]=mkdir(outputDirectory);
    if ~ok
        error('Impossible de creer le dossier des resultats : %s',message)
    end
end

csvFile=fullfile(projectDirectory,'resultats_adaptation_residuelle.csv');
fileId=fopen(csvFile,'w');
if fileId<0
    error('Impossible de creer le fichier de resultats : %s',csvFile)
end
fileCleanup=onCleanup(@() fclose(fileId));
fprintf(fileId,'epsilon,iteration,elements,dof,error,eta,hmin\n');
for k=1:numel(results)
    fprintf(fileId,'%.16g,%d,%d,%d,%.16g,%.16g,%.16g\n', ...
        results(k).epsilon,results(k).iteration,results(k).elements, ...
        results(k).dof,results(k).error,results(k).eta,results(k).hmin);
end
clear fileCleanup

legendLabels=cell(numel(epsilons),1);
for iEpsilon=1:numel(epsilons)
    epsilon=epsilons(iEpsilon);
    legendLabels{iEpsilon}=sprintf('epsilon = %.0e',epsilon);
end
plotFile=fullfile(outputDirectory,'convergence_residuelle.png');
figureHandle=figure('Visible','off');
if exist('OCTAVE_VERSION','builtin')
    toolkits=available_graphics_toolkits();
    if any(strcmp(toolkits,'gnuplot'))
        graphics_toolkit(figureHandle,'gnuplot')
    end
end
hold on
lineHandles=cell(numel(epsilons),1);
for iEpsilon=1:numel(epsilons)
    epsilon=epsilons(iEpsilon);
    selected=[results.epsilon]==epsilon;
    lineHandles{iEpsilon}=loglog( ...
        [results(selected).dof],[results(selected).error],'-o', ...
        'LineWidth',1.2,'MarkerSize',4);
end
grid on
xlabel('Nombre de degres de liberte')
ylabel('Erreur dans la norme d''energie')
title('Adaptation residuelle : convergence')
xLimits=xlim;
yLimits=ylim;
labelX=10^(log10(xLimits(1))+0.74*(log10(xLimits(2))-log10(xLimits(1))));
for iEpsilon=1:numel(epsilons)
    fraction=0.96-0.075*(iEpsilon-1);
    labelY=10^(log10(yLimits(1))+fraction*(log10(yLimits(2))-log10(yLimits(1))));
    text(labelX,labelY,legendLabels{iEpsilon}, ...
        'Color',get(lineHandles{iEpsilon},'Color'),'FontSize',9, ...
        'BackgroundColor','white')
end
temporaryPlot=[tempname,'.png'];
print(figureHandle,temporaryPlot,'-dpng','-r200')
close(figureHandle)
plotInfo=dir(temporaryPlot);
if isempty(plotInfo) || plotInfo.bytes==0
    error('La generation du graphique a echoue : %s',plotFile)
end
[ok,message]=movefile(temporaryPlot,plotFile,'f');
if ~ok
    error('Impossible d''enregistrer le graphique : %s',message)
end

meshFile=fullfile(outputDirectory,'maillages_adaptes.png');
meshFigure=figure('Visible','off');
if exist('OCTAVE_VERSION','builtin') && any(strcmp( ...
        available_graphics_toolkits(),'gnuplot'))
    graphics_toolkit(meshFigure,'gnuplot')
end
hold on
for iEpsilon=1:numel(epsilons)
    for iNode=1:numel(finalMeshes{iEpsilon})
        node=finalMeshes{iEpsilon}(iNode);
        plot([node,node],[iEpsilon-0.12,iEpsilon+0.12], ...
            'k-','LineWidth',1)
    end
end
xlim([0,1])
ylim([0.5,numel(epsilons)+0.5])
set(gca,'YTick',1:numel(epsilons),'YTickLabel',legendLabels)
grid on
xlabel('Position x')
ylabel('epsilon')
title('Maillages apres dix adaptations')
temporaryMeshPlot=[tempname,'.png'];
print(meshFigure,temporaryMeshPlot,'-dpng','-r200')
close(meshFigure)
meshInfo=dir(temporaryMeshPlot);
if isempty(meshInfo) || meshInfo.bytes==0
    error('La generation du graphique de maillage a echoue : %s',meshFile)
end
[ok,message]=movefile(temporaryMeshPlot,meshFile,'f');
if ~ok
    error('Impossible d''enregistrer le graphique de maillage : %s',message)
end

fprintf('Resultats CSV : %s\n',csvFile)
fprintf('Courbe de convergence : %s\n',plotFile)
fprintf('Maillages adaptes : %s\n',meshFile)
end

function plot_fig4_from_export()
% Replot Fig. 4H, J and K from deterministic model-export tables.

scriptDir = fileparts(mfilename('fullpath'));
rootDir = fileparts(scriptDir);
dataDir = fullfile(rootDir, 'data', 'fig4');
outDir = fullfile(rootDir, 'reproduced_figures');
if ~exist(outDir, 'dir'); mkdir(outDir); end

set(groot, 'defaultFigureVisible', 'on');
set(groot, 'defaultAxesFontName', 'Arial');
set(groot, 'defaultTextFontName', 'Arial');
set(groot, 'defaultAxesFontSize', 10);

H = readtable(fullfile(dataDir,'fig4H_inducer_step_trajectories.csv'));
J = readtable(fullfile(dataDir,'fig4JK_inducer_step_scan.csv'));
K = readtable(fullfile(dataDir,'fig4JK_inducer_step_refined_epsilon21.csv'));

fig = figure('Color','w','Position',[100 100 1260 400]);
tl = tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');

axH = nexttile(tl); hold(axH,'on');
plot(axH,H.Time_h,H.OrthogonalFractionStrain1,'--','Color',[0.15 0.45 0.75],'LineWidth',1.5);
plot(axH,H.Time_h,H.OrthogonalFractionStrain2,'--','Color',[0.85 0.30 0.20],'LineWidth',1.5);
plot(axH,H.Time_h,H.CrosstalkFractionStrain1,'-','Color',[0.15 0.45 0.75],'LineWidth',2.0);
plot(axH,H.Time_h,H.CrosstalkFractionStrain2,'-','Color',[0.85 0.30 0.20],'LineWidth',2.0);
xline(axH,4,':','Induction','LabelOrientation','horizontal');
xlabel(axH,'Time (h)'); ylabel(axH,'Population fraction');
axH.Title.String = 'H  Composition trajectories'; axH.Title.FontWeight = 'bold';
ylim(axH,[0 1]); box(axH,'off');

axJ = nexttile(tl); hold(axJ,'on');
plot(axJ,J.Coefficient,J.BalanceSymmetric,'Color',[0.25 0.25 0.25],'LineWidth',1.5);
plot(axJ,J.Coefficient,J.BalanceEpsilon12Only,'Color',[0.60 0.35 0.70],'LineWidth',1.5);
plot(axJ,J.Coefficient,J.BalanceEpsilon21Only,'Color',[0.00 0.55 0.45],'LineWidth',2.0);
xlabel(axJ,'Crosstalk coefficient'); ylabel(axJ,'Terminal balance index');
axJ.Title.String = 'J  Directional crosstalk scan'; axJ.Title.FontWeight = 'bold';
legend(axJ,{'Symmetric','epsilon12 only','epsilon21 only'}, ...
    'Location','best','Box','off');
box(axJ,'off');

axK = nexttile(tl); hold(axK,'on');
plot(axK,K.Epsilon21,K.FinalFractionStrain1,'Color',[0.15 0.45 0.75],'LineWidth',1.8);
plot(axK,K.Epsilon21,K.FinalFractionStrain2,'Color',[0.85 0.30 0.20],'LineWidth',1.8);
[~,idx] = max(K.TerminalBalanceIndex);
xline(axK,K.Epsilon21(idx),':',sprintf('Optimum %.3f',K.Epsilon21(idx)), ...
    'LabelOrientation','horizontal');
xlabel(axK,'epsilon21'); ylabel(axK,'Final population fraction');
axK.Title.String = 'K  Refined one-way scan'; axK.Title.FontWeight = 'bold';
legend(axK,{'Strain 1','Strain 2'},'Location','best','Box','off');
ylim(axK,[0 1]); box(axK,'off');

exportgraphics(fig,fullfile(outDir,'Fig4_HJK_reproduced.png'),'Resolution',300);
exportgraphics(fig,fullfile(outDir,'Fig4_HJK_reproduced.pdf'),'ContentType','vector');
savefig(fig,fullfile(outDir,'Fig4_HJK_reproduced.fig'));
end


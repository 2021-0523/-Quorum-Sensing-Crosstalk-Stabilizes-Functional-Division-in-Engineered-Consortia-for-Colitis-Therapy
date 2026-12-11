function outputs = Figure1_submission()
% Display and export Figure 1 panels C, D, E and F separately.

rootDir = fileparts(mfilename('fullpath'));
sourceDir = fullfile(rootDir, 'source_data');
outputDir = fullfile(rootDir, 'figure_output');
if ~exist(outputDir, 'dir'); mkdir(outputDir); end

files.resampling = fullfile(sourceDir, 'science_framework_roc_source_data.tsv');
files.shannonSummary = fullfile(sourceDir, 'science_fig1a_digitized_box_summaries.tsv');
files.shannonSamples = fullfile(sourceDir, 'gmrepo_eight_genus_shannon_sample_data.tsv');
files.shannonStats = fullfile(sourceDir, 'gmrepo_eight_genus_shannon_statistics.tsv');
files.qsembiSamples = fullfile(sourceDir, 'panel_F_ibdmdb_gmrepo_qs_embi_source_data.tsv');
files.qsembiStats = fullfile(sourceDir, 'panel_F_ibdmdb_gmrepo_qs_embi_statistics.tsv');
names = fieldnames(files);
for k = 1:numel(names)
    assert(isfile(files.(names{k})), 'Missing source file: %s', files.(names{k}));
end

[plotData, summary] = calculate_cd(files.resampling);
writetable(summary, fullfile(outputDir, 'Figure1_panels_CD_summary.tsv'), ...
    'FileType', 'text', 'Delimiter', '\t');
writetable(plotData, fullfile(outputDir, 'Figure1_panels_CD_plotting_data.tsv'), ...
    'FileType', 'text', 'Delimiter', '\t');

colors = [239 72 54; 126 87 194; 50 111 178; 0 145 130] ./ 255;
figC = panel_c(summary, colors);
figD = panel_d(summary, colors);
figE = panel_e(files.shannonSummary, files.shannonSamples, files.shannonStats);
figF = panel_f(files.qsembiSamples, files.qsembiStats);

outputs.C = export_one(figC, outputDir, 'Figure1_panel_C');
outputs.D = export_one(figD, outputDir, 'Figure1_panel_D');
outputs.E = export_one(figE, outputDir, 'Figure1_panel_E');
outputs.F = export_one(figF, outputDir, 'Figure1_panel_F');
outputs.summary = summary;
outputs.outputDir = outputDir;

% Keep all four independent windows visible.
figure(figC); figure(figD); figure(figE); figure(figF);
drawnow;
disp(summary);
disp(outputs);
end

function [out, summary] = calculate_cd(inputFile)
T = readtable(inputFile, 'FileType', 'text', 'Delimiter', '\t', ...
    'TextType', 'string', 'VariableNamingRule', 'preserve');
T.group = string(T.group);
fields = {'QS_EMBI', 'ENBI', 'Shannon', 'FB_proxy'};
labels = {'QS-EMBI', 'ENBI', 'Shannon', 'F/B proxy'};
repeats = unique(T.repeat, 'sorted');
assert(numel(repeats) == 500, 'Expected 500 repeats.');
h = sortrows(T(T.group == "Healthy", :), 'repeat');
d = sortrows(T(T.group == "IBD", :), 'repeat');
assert(isequal(h.repeat, d.repeat), 'Healthy and IBD repeats do not match.');

H = nan(numel(repeats), 4);
D = H;
for m = 1:4
    H(:, m) = h.(fields{m});
    D(:, m) = d.(fields{m});
end
rawGap = D - H;
direction = sign(median(rawGap, 1));
alignedGap = rawGap .* direction;
pooledSD = sqrt((var(H, 0, 1) + var(D, 0, 1)) ./ 2);
zGap = alignedGap ./ pooledSD;
separation = median(zGap, 1)';
q025 = quantile(zGap, 0.025, 1)';
q975 = quantile(zGap, 0.975, 1)';
gapCV = (std(alignedGap, 0, 1) ./ abs(mean(alignedGap, 1)))';
consistency = mean(alignedGap > 0, 1)';

summary = table(string(labels(:)), separation, q025, q975, gapCV, consistency, ...
    'VariableNames', {'Metric', 'MedianStandardizedSeparation', ...
    'EmpiricalQ025', 'EmpiricalQ975', 'PairedGapCV', 'DirectionConsistency'});
out = table(repeats);
for m = 1:4
    key = matlab.lang.makeValidName(labels{m});
    out.([key '_Healthy']) = H(:, m);
    out.([key '_IBD']) = D(:, m);
    out.([key '_AlignedRawGap']) = alignedGap(:, m);
    out.([key '_StandardizedGap']) = zGap(:, m);
end
end

function fig = panel_c(S, colors)
fig = new_figure();
ax = axes(fig, 'Position', [0.23 0.18 0.72 0.75]);
hold(ax, 'on');
y = (height(S):-1:1)';
for m = 1:height(S)
    center = S.MedianStandardizedSeparation(m);
    low = S.EmpiricalQ025(m);
    high = S.EmpiricalQ975(m);
    errorbar(ax, center, y(m), center-low, high-center, 'horizontal', 'o', ...
        'Color', colors(m, :), 'MarkerFaceColor', colors(m, :), ...
        'MarkerSize', 5.5, 'LineWidth', 1.2, 'CapSize', 7);
    text(ax, high+0.35, y(m), sprintf('%.2f', center), ...
        'Color', colors(m, :), 'FontName', 'Arial', 'FontSize', 9, ...
        'VerticalAlignment', 'middle');
end
set(ax, 'YTick', 1:height(S), 'YTickLabel', flipud(cellstr(S.Metric)), ...
    'YLim', [0.4 height(S)+0.6]);
xlim(ax, [0 19]); xticks(ax, [0 5 10 15]);
xlabel(ax, 'Standardized IBD - healthy separation');
style_axes(ax, true);
panel_letter(fig, 'C');
end

function fig = panel_d(S, colors)
fig = new_figure();
ax = axes(fig, 'Position', [0.23 0.18 0.72 0.75]);
hold(ax, 'on');
y = (height(S):-1:1)';
for m = 1:height(S)
    value = S.PairedGapCV(m);
    barh(ax, y(m), value, 0.56, 'FaceColor', colors(m, :), ...
        'EdgeColor', 'none', 'FaceAlpha', 0.82);
    text(ax, value+0.008, y(m), sprintf('%.3f', value), ...
        'Color', colors(m, :), 'FontName', 'Arial', 'FontSize', 9, ...
        'VerticalAlignment', 'middle');
end
set(ax, 'YTick', 1:height(S), 'YTickLabel', flipud(cellstr(S.Metric)), ...
    'YLim', [0.4 height(S)+0.6]);
xlim(ax, [0 0.34]); xticks(ax, 0:0.05:0.30);
xlabel(ax, 'Coefficient of variation of paired gap');
style_axes(ax, true);
panel_letter(fig, 'D');
end

function fig = panel_e(summaryFile, sampleFile, statsFile)
D = readtable(summaryFile, 'FileType', 'text', 'Delimiter', '\t', ...
    'TextType', 'string', 'VariableNamingRule', 'preserve');
G = readtable(sampleFile, 'FileType', 'text', 'Delimiter', '\t', ...
    'TextType', 'string', 'VariableNamingRule', 'preserve', 'TreatAsMissing', 'NA');
S = readtable(statsFile, 'FileType', 'text', 'Delimiter', '\t', ...
    'TextType', 'string', 'VariableNamingRule', 'preserve', 'TreatAsMissing', 'NA');
hc = [0.09 0.44 0.64]; ic = [0.80 0.11 0.18]; ec = [0.16 0.16 0.16];
offset = 0.18; boxWidth = 0.30;
fig = new_figure();
ax = axes(fig, 'Position', [0.18 0.18 0.77 0.75]);
hold(ax, 'on');

hRow = D(D.cohort == "IBD-MDB" & D.group == "Healthy", :);
iRow = D(D.cohort == "IBD-MDB" & D.group == "IBD", :);
assert(height(hRow) == 1 && height(iRow) == 1, 'Missing IBD-MDB Shannon rows.');
summary_box(ax, 1-offset, hRow, hc, ec, boxWidth);
summary_box(ax, 1+offset, iRow, ic, ec, boxWidth);
simple_bracket(ax, 1-offset, 1+offset, 3.66, 0.08, 'P < 10^{-17}');

healthy = G.eight_genus_shannon(G.group == "Healthy" & ~isnan(G.eight_genus_shannon));
ibd = G.eight_genus_shannon(G.group == "IBD" & ~isnan(G.eight_genus_shannon));
cmp = S(S.row_type == "comparison", :);
boxchart(ax, (2-offset)*ones(size(healthy)), healthy, 'BoxFaceColor', hc, ...
    'BoxEdgeColor', ec, 'BoxFaceAlpha', 0.88, 'BoxWidth', boxWidth, ...
    'LineWidth', 1.0, 'MarkerStyle', 'none', 'WhiskerLineColor', ec);
boxchart(ax, (2+offset)*ones(size(ibd)), ibd, 'BoxFaceColor', ic, ...
    'BoxEdgeColor', ec, 'BoxFaceAlpha', 0.88, 'BoxWidth', boxWidth, ...
    'LineWidth', 1.0, 'MarkerStyle', 'none', 'WhiskerLineColor', ec);
simple_bracket(ax, 2-offset, 2+offset, 2.30, 0.08, ...
    sprintf('P = %.2e', cmp.p_two_sided_asymptotic(1)));

set(ax, 'XLim', [0.48 2.52], 'YLim', [0 3.95], 'XTick', [1 2], ...
    'XTickLabel', {'IBD-MDB', 'GMrepo'}, 'YTick', 0:1:3);
ylabel(ax, 'Shannon index');
style_axes(ax, false);
lh = plot(ax, nan, nan, 's', 'MarkerSize', 8, 'MarkerFaceColor', hc, 'MarkerEdgeColor', ec);
li = plot(ax, nan, nan, 's', 'MarkerSize', 8, 'MarkerFaceColor', ic, 'MarkerEdgeColor', ec);
legend(ax, [lh li], {'Healthy', 'IBD'}, 'Location', 'northeast', ...
    'Orientation', 'horizontal', 'Box', 'off', 'FontName', 'Arial', 'FontSize', 8);
panel_letter(fig, 'E');
end

function fig = panel_f(sampleFile, statsFile)
Q = readtable(sampleFile, 'FileType', 'text', 'Delimiter', '\t', ...
    'TextType', 'string', 'VariableNamingRule', 'preserve');
S = readtable(statsFile, 'FileType', 'text', 'Delimiter', '\t', ...
    'TextType', 'string', 'VariableNamingRule', 'preserve');
hc = [55 103 145]./255; ic = [186 67 65]./255; ac = [0.15 0.15 0.15];
positions = [1 2 4 5];
scores = {
    Q.QS_EMBI(Q.Cohort == "IBD-MDB" & Q.Group == "Healthy")
    Q.QS_EMBI(Q.Cohort == "IBD-MDB" & Q.Group == "IBD")
    Q.QS_EMBI(Q.Cohort == "GMrepo" & Q.Group == "Healthy")
    Q.QS_EMBI(Q.Cohort == "GMrepo" & Q.Group == "IBD")};

fig = new_figure();
ax = axes(fig, 'Position', [0.16 0.22 0.80 0.70]);
hold(ax, 'on');
for k = 1:4
    c = hc; if k == 2 || k == 4; c = ic; end
    boxchart(ax, positions(k)*ones(numel(scores{k}), 1), scores{k}, ...
        'BoxFaceColor', c, 'BoxEdgeColor', c, 'BoxFaceAlpha', 0.42, ...
        'BoxWidth', 0.58, 'MarkerStyle', 'none', 'LineWidth', 1.05);
    n = min(700, numel(scores{k}));
    idx = unique(round(linspace(1, numel(scores{k}), n)));
    jitter = 0.15*sin((1:numel(idx))'*2.39996 + 0.7*k);
    scatter(ax, positions(k)+jitter, scores{k}(idx), 6, c, 'filled', ...
        'MarkerFaceAlpha', 0.10, 'MarkerEdgeAlpha', 0.10);
end
r1 = S(S.Cohort == "IBD-MDB", :); r2 = S(S.Cohort == "GMrepo", :);
qsembi_bracket(ax, 1, 2, 86, r1.P_Holm_two_sided(1), r1.Rank_biserial_r(1), ac);
qsembi_bracket(ax, 4, 5, 86, r2.P_Holm_two_sided(1), r2.Rank_biserial_r(1), ac);
xlim(ax, [0.35 5.65]); ylim(ax, [0 100]);
xticks(ax, positions); xticklabels(ax, {'Healthy', 'IBD', 'Healthy', 'IBD'});
ylabel(ax, 'QS-EMBI score (0-100)'); set(ax, 'YTick', 0:20:100);
style_axes(ax, false);
text(ax, 0.217, -0.16, 'IBD-MDB', 'Units', 'normalized', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
    'FontName', 'Arial', 'FontSize', 10, 'Clipping', 'off');
text(ax, 0.783, -0.16, 'GMrepo', 'Units', 'normalized', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
    'FontName', 'Arial', 'FontSize', 10, 'Clipping', 'off');
panel_letter(fig, 'F');
end

function fig = new_figure()
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 10 8], ...
    'PaperPositionMode', 'auto', 'Renderer', 'painters', 'Visible', 'on');
end

function paths = export_one(fig, outputDir, stem)
paths.pdf = fullfile(outputDir, [stem '.pdf']);
paths.tiff = fullfile(outputDir, [stem '.tif']);
paths.png = fullfile(outputDir, [stem '.png']);
paths.fig = fullfile(outputDir, [stem '.fig']);
exportgraphics(fig, paths.pdf, 'ContentType', 'vector');
exportgraphics(fig, paths.tiff, 'Resolution', 600);
exportgraphics(fig, paths.png, 'Resolution', 600);
savefig(fig, paths.fig);
end

function style_axes(ax, boxed)
state = 'off'; if boxed; state = 'on'; end
set(ax, 'FontName', 'Arial', 'FontSize', 10, 'LineWidth', 0.9, ...
    'TickDir', 'out', 'Box', state, 'Layer', 'top', 'Color', 'none', ...
    'XColor', [0.12 0.12 0.12], 'YColor', [0.12 0.12 0.12]);
end

function panel_letter(fig, letter)
annotation(fig, 'textbox', [0.025 0.94 0.05 0.04], 'String', letter, ...
    'LineStyle', 'none', 'Margin', 0, 'FontName', 'Arial', ...
    'FontSize', 11, 'FontWeight', 'normal', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
end

function summary_box(ax, x, row, fc, ec, width)
rectangle(ax, 'Position', [x-width/2 row.q1 width row.q3-row.q1], ...
    'FaceColor', fc, 'EdgeColor', ec, 'LineWidth', 1.0);
plot(ax, [x-width/2 x+width/2], [row.median row.median], 'Color', ec, 'LineWidth', 1.4);
plot(ax, [x x], [row.whisker_low row.q1], 'Color', ec, 'LineWidth', 1.0);
plot(ax, [x x], [row.q3 row.whisker_high], 'Color', ec, 'LineWidth', 1.0);
cap = width*0.55;
plot(ax, [x-cap/2 x+cap/2], [row.whisker_low row.whisker_low], 'Color', ec);
plot(ax, [x-cap/2 x+cap/2], [row.whisker_high row.whisker_high], 'Color', ec);
end

function simple_bracket(ax, x1, x2, y, tickHeight, label)
plot(ax, [x1 x1 x2 x2], [y-tickHeight y y y-tickHeight], ...
    'Color', [0.12 0.12 0.12], 'LineWidth', 0.9);
text(ax, mean([x1 x2]), y+tickHeight*0.35, label, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
    'FontName', 'Arial', 'FontSize', 8.2, 'Interpreter', 'tex');
end

function qsembi_bracket(ax, x1, x2, y, p, r, color)
plot(ax, [x1 x1 x2 x2], [y-1.5 y y y-1.5], '-', ...
    'Color', color, 'LineWidth', 0.85, 'Clipping', 'off');
label = sprintf('P_{Holm} = %s\nr_{rb} = %.3f', p_label(p), r);
text(ax, (x1+x2)/2, y+1.0, label, 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', 'FontName', 'Arial', ...
    'FontSize', 9, 'Interpreter', 'tex');
end

function label = p_label(p)
if p < 1e-4
    e = floor(log10(p)); c = p/10^e;
    label = sprintf('%.2f \\times 10^{%d}', c, e);
else
    label = sprintf('%.4f', p);
end
end

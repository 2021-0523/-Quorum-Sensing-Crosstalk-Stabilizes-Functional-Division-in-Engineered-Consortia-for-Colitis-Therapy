function outputs = Figure6_submission()
% FIGURE6_SUBMISSION Rebuild the six-panel Figure 6 for journal submission.
%
% Panel-to-source mapping
% A  results.fit3.summary.Control and results.data.T3.Control
% B  results.fit3.summary.Control, results.fitLinear.summary.Control,
%    and results.data.T3.Control
% C  results.fit2.param.lambda
% D  results.fit3.param.lambda
% E  results.phaseOrth
% F  results.phaseCross
%
% Place this file beside the source_data folder supplied in the package.
% The script uses relative paths and exports PDF, TIFF, PNG and FIG files.
% Figure windows remain open after export.

scriptDir = fileparts(mfilename('fullpath'));
dataFile = fullfile(scriptDir, 'source_data', ...
    'Figure6_three_strain_fit_results.mat');
outputDir = fullfile(scriptDir, 'figure_output');

assert(isfile(dataFile), 'Source data not found: %s', dataFile);
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

loaded = load(dataFile, 'results');
assert(isfield(loaded, 'results'), ...
    'The MAT file must contain a variable named results.');
R = loaded.results;
validate_results(R);

colors.blue = [0.00 0.45 0.70];
colors.green = [0.00 0.62 0.45];
colors.red = [0.84 0.37 0.00];
colors.gray = [0.24 0.24 0.24];
colors.linear = [0.80 0.20 0.20];
colors.trajectories = [
    0.00 0.45 0.70
    0.90 0.62 0.00
    0.00 0.62 0.45
    0.80 0.47 0.65
    0.34 0.71 0.91
    0.94 0.89 0.26];

fig = figure('Color', 'w', 'Units', 'centimeters', ...
    'Position', [2 2 18.0 22.0], ...
    'PaperPositionMode', 'auto', 'Visible', 'on');
layout = tiledlayout(fig, 3, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');

axA = nexttile(layout, 1);
plot_control_fit(axA, R, colors);

axB = nexttile(layout, 2);
plot_model_comparison(axB, R, colors);

maxLambda = max([R.fit2.param.lambda(:); R.fit3.param.lambda(:)]);
axC = nexttile(layout, 3);
plot_interaction_matrix(axC, R.fit2.param.lambda, maxLambda, ...
    'Orthogonal \lambda_{ij}', false);

axD = nexttile(layout, 4);
plot_interaction_matrix(axD, R.fit3.param.lambda, maxLambda, ...
    'Crosstalk \lambda_{ij}', true);

axE = nexttile(layout, 5);
plot_phase_trajectories(axE, R.phaseOrth, colors.trajectories, ...
    'Orthogonal group');

axF = nexttile(layout, 6);
plot_phase_trajectories(axF, R.phaseCross, colors.trajectories, ...
    'Crosstalk group');

drawnow;
add_panel_label(fig, axA, 'A');
add_panel_label(fig, axB, 'B');
add_panel_label(fig, axC, 'C');
add_panel_label(fig, axD, 'D');
add_panel_label(fig, axE, 'E');
add_panel_label(fig, axF, 'F');

pdfFile = fullfile(outputDir, 'Figure6_submission.pdf');
tiffFile = fullfile(outputDir, 'Figure6_submission.tif');
pngFile = fullfile(outputDir, 'Figure6_submission.png');
figFile = fullfile(outputDir, 'Figure6_submission.fig');

exportgraphics(fig, pdfFile, 'ContentType', 'vector');
exportgraphics(fig, tiffFile, 'Resolution', 600);
exportgraphics(fig, pngFile, 'Resolution', 600);
savefig(fig, figFile);

write_source_tables(R, outputDir);

outputs = struct('figure', fig, 'pdf', pdfFile, 'tiff', tiffFile, ...
    'png', pngFile, 'fig', figFile, 'outputDir', outputDir);
disp(outputs);
end

function validate_results(R)
required = {'data', 'fit2', 'fit3', 'fitLinear', ...
    'phaseOrth', 'phaseCross'};
for i = 1:numel(required)
    assert(isfield(R, required{i}), ...
        'Missing results field: %s', required{i});
end
assert(isfield(R.data, 'T3') && isfield(R.data.T3, 'Control'), ...
    'Missing T3 Control observations.');
assert(isfield(R.fit3, 'summary') && ...
    isfield(R.fit3.summary, 'Control'), ...
    'Missing nonlinear gLV Control fit.');
assert(isfield(R.fitLinear, 'summary') && ...
    isfield(R.fitLinear.summary, 'Control'), ...
    'Missing linear gLV Control fit.');
end

function plot_control_fit(ax, R, colors)
sim = R.fit3.summary.Control;
data = R.data.T3.Control;
strainColors = [colors.blue; colors.green; colors.red];
labels = {'Blue strain', 'Green strain', 'Red strain'};

hold(ax, 'on');
lineHandles = gobjects(3, 1);
for j = 1:3
    lineHandles(j) = plot(ax, sim.timeDense, sim.yDense(:, j), '-', ...
        'Color', strainColors(j, :), 'LineWidth', 1.6);
    if isfield(data, 'sdFracMat') && ...
            size(data.sdFracMat, 2) >= j && ...
            any(isfinite(data.sdFracMat(:, j)))
        errorbar(ax, data.time, data.fracMat(:, j), ...
            data.sdFracMat(:, j), 'o', ...
            'Color', strainColors(j, :), ...
            'MarkerFaceColor', strainColors(j, :), ...
            'MarkerSize', 4.0, 'LineWidth', 0.8, ...
            'CapSize', 3.0, 'LineStyle', 'none');
    else
        plot(ax, data.time, data.fracMat(:, j), 'o', ...
            'Color', strainColors(j, :), ...
            'MarkerFaceColor', strainColors(j, :), ...
            'MarkerSize', 4.0, 'LineWidth', 0.8);
    end
end

xlabel(ax, 'Time (h)');
ylabel(ax, 'Relative abundance');
xlim(ax, [3 25]);
ylim(ax, [0 0.8]);
xticks(ax, [5 10 15 20 25]);
yticks(ax, 0:0.2:0.8);
legend(ax, lineHandles, labels, 'Location', 'northeast', ...
    'Box', 'off', 'FontName', 'Arial', 'FontSize', 8);
style_cartesian_axes(ax);
end

function plot_model_comparison(ax, R, colors)
simNonlinear = R.fit3.summary.Control;
simLinear = R.fitLinear.summary.Control;
data = R.data.T3.Control;

hold(ax, 'on');
h1 = plot(ax, simNonlinear.timeDense, simNonlinear.yDense(:, 1), ...
    '-', 'Color', colors.gray, 'LineWidth', 1.6);
h2 = plot(ax, simLinear.timeDense, simLinear.yDense(:, 1), ...
    '--', 'Color', colors.linear, 'LineWidth', 1.5);
h3 = plot(ax, data.time, data.fracMat(:, 1), 'o', ...
    'Color', colors.gray, 'MarkerFaceColor', colors.gray, ...
    'MarkerSize', 4.0, 'LineWidth', 0.8);

xlabel(ax, 'Time (h)');
ylabel(ax, 'Blue strain fraction');
xlim(ax, [3 25]);
ylim(ax, [0 0.8]);
xticks(ax, [5 10 15 20 25]);
yticks(ax, 0:0.2:0.8);
legend(ax, [h1 h2 h3], ...
    {'Nonlinear gLV', 'Linear gLV', 'Observed data'}, ...
    'Location', 'northeast', 'Box', 'off', ...
    'FontName', 'Arial', 'FontSize', 8);
style_cartesian_axes(ax);
end

function plot_interaction_matrix(ax, M, maxValue, titleText, showBar)
imagesc(ax, M);
axis(ax, 'image');
caxis(ax, [0 maxValue]);
colormap(ax, parula(256));
set(ax, 'XTick', 1:3, 'XTickLabel', {'B', 'G', 'R'}, ...
    'YTick', 1:3, 'YTickLabel', {'B', 'G', 'R'}, ...
    'TickLength', [0 0], 'FontName', 'Arial', 'FontSize', 10, ...
    'LineWidth', 0.8, 'Box', 'on');
ax.Title.String = titleText;
ax.Title.FontName = 'Arial';
ax.Title.FontSize = 10;
ax.Title.FontWeight = 'normal';

for i = 1:size(M, 1)
    for j = 1:size(M, 2)
        textColor = [1 1 1];
        if M(i, j) > 0.55 * maxValue
            textColor = [0 0 0];
        end
        text(ax, j, i, sprintf('%.2f', M(i, j)), ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', ...
            'Color', textColor, 'FontName', 'Arial', 'FontSize', 9);
    end
end

if showBar
    cb = colorbar(ax, 'eastoutside');
    cb.FontName = 'Arial';
    cb.FontSize = 9;
end
end

function plot_phase_trajectories(ax, trajectories, trajectoryColors, titleText)
hold(ax, 'on');
for i = 1:numel(trajectories)
    trajectory = trajectories{i};
    color = trajectoryColors(1 + mod(i - 1, ...
        size(trajectoryColors, 1)), :);
    plot3(ax, trajectory(:, 1) * 100, ...
        trajectory(:, 2) * 100, trajectory(:, 3) * 100, ...
        '-', 'Color', color, 'LineWidth', 1.5);
    plot3(ax, trajectory(1, 1) * 100, ...
        trajectory(1, 2) * 100, trajectory(1, 3) * 100, ...
        'o', 'Color', color, 'MarkerFaceColor', 'w', ...
        'MarkerSize', 4.0, 'LineWidth', 0.8);
    plot3(ax, trajectory(end, 1) * 100, ...
        trajectory(end, 2) * 100, trajectory(end, 3) * 100, ...
        's', 'Color', color, 'MarkerFaceColor', color, ...
        'MarkerSize', 3.5, 'LineWidth', 0.7);
end

xlabel(ax, 'N_1 (Blue)');
ylabel(ax, 'N_2 (Green)');
zlabel(ax, 'N_3 (Red)');
xlim(ax, [0 100]);
ylim(ax, [0 100]);
zlim(ax, [0 100]);
xticks(ax, 0:20:100);
yticks(ax, 0:20:100);
zticks(ax, 0:20:100);
view(ax, [38 22]);
grid(ax, 'on');
set(ax, 'FontName', 'Arial', 'FontSize', 10, ...
    'LineWidth', 0.8, 'TickDir', 'out', 'Box', 'on');
ax.Title.String = titleText;
ax.Title.FontName = 'Arial';
ax.Title.FontSize = 10;
ax.Title.FontWeight = 'normal';
end

function style_cartesian_axes(ax)
set(ax, 'FontName', 'Arial', 'FontSize', 10, ...
    'Box', 'off', 'TickDir', 'out', 'LineWidth', 0.8, ...
    'XColor', [0.15 0.15 0.15], ...
    'YColor', [0.15 0.15 0.15]);
end

function add_panel_label(fig, ax, label)
position = ax.Position;
annotation(fig, 'textbox', ...
    [max(0.005, position(1) - 0.045), ...
    min(0.965, position(2) + position(4) - 0.005), 0.035, 0.03], ...
    'String', label, 'LineStyle', 'none', ...
    'FontName', 'Arial', 'FontWeight', 'bold', 'FontSize', 11, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
    'Margin', 0);
end

function write_source_tables(R, outputDir)
data = R.data.T3.Control;
nonlinear = interp1(R.fit3.summary.Control.timeDense(:), ...
    R.fit3.summary.Control.yDense, data.time(:), 'linear', 'extrap');
linear = interp1(R.fitLinear.summary.Control.timeDense(:), ...
    R.fitLinear.summary.Control.yDense, data.time(:), 'linear', 'extrap');

panelAB = table(data.time(:), data.fracMat(:, 1), ...
    data.fracMat(:, 2), data.fracMat(:, 3), ...
    nonlinear(:, 1), nonlinear(:, 2), nonlinear(:, 3), ...
    linear(:, 1), linear(:, 2), linear(:, 3), ...
    'VariableNames', {'Time_h', 'ObservedBlue', 'ObservedGreen', ...
    'ObservedRed', 'NonlinearBlue', 'NonlinearGreen', ...
    'NonlinearRed', 'LinearBlue', 'LinearGreen', 'LinearRed'});

if isfield(data, 'sdFracMat') && ...
        isequal(size(data.sdFracMat), size(data.fracMat))
    panelAB.SDBlue = data.sdFracMat(:, 1);
    panelAB.SDGreen = data.sdFracMat(:, 2);
    panelAB.SDRed = data.sdFracMat(:, 3);
end
writetable(panelAB, fullfile(outputDir, ...
    'Figure6_panels_AB_source_data.csv'));

systems = {'Orthogonal'; 'Crosstalk'};
matrices = {R.fit2.param.lambda; R.fit3.param.lambda};
members = {'Blue', 'Green', 'Red'};
matrixRows = table();
for s = 1:2
    M = matrices{s};
    for i = 1:3
        for j = 1:3
            row = table(string(systems{s}), string(members{i}), ...
                string(members{j}), M(i, j), ...
                'VariableNames', {'System', 'TargetStrain', ...
                'SourceStrain', 'EffectiveInhibition'});
            matrixRows = [matrixRows; row]; %#ok<AGROW>
        end
    end
end
writetable(matrixRows, fullfile(outputDir, ...
    'Figure6_panels_CD_source_data.csv'));

systems = {'Orthogonal', 'Crosstalk'};
sets = {R.phaseOrth, R.phaseCross};
phaseRows = table();
for s = 1:2
    trajectories = sets{s};
    for k = 1:numel(trajectories)
        X = trajectories{k};
        n = size(X, 1);
        block = table(repmat(string(systems{s}), n, 1), ...
            repmat(k, n, 1), (0:n-1)', X(:, 1), X(:, 2), X(:, 3), ...
            'VariableNames', {'System', 'InitialCondition', 'Step', ...
            'BlueFraction', 'GreenFraction', 'RedFraction'});
        phaseRows = [phaseRows; block]; %#ok<AGROW>
    end
end
writetable(phaseRows, fullfile(outputDir, ...
    'Figure6_panels_EF_source_data.csv'));
end

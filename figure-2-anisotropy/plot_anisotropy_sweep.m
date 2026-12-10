function plot_anisotropy_sweep(outputFile)
% Recreate the two panels in Figure 2 from the archived Monte Carlo fits.
% Call plot_anisotropy_sweep or pass an output PNG filename.
folder = fileparts(mfilename('fullpath'));
if nargin == 0
    outputFile = fullfile(folder, 'figure2_replotted.png');
end
data = readtable(fullfile(folder, 'anisotropy_sweep.csv'));

fig = figure('Color', 'white', 'Position', [80 80 1050 480]);
panels = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
fullSweep = nexttile(panels);
nearCutoff = nexttile(panels);
hold(fullSweep, 'on')
hold(nearCutoff, 'on')
colors = [0.62 0.29 0.05; 0.74 0.48 0.07; 0.00 0.54 0.48; ...
          0.00 0.31 0.56; 0.51 0.29 0.54];
markers = {'o', 's', '^', 'd', 'v'};
gValues = unique(data.g);
curves = gobjects(size(gValues));
for k = 1:numel(gValues)
    group = sortrows(data(data.g == gValues(k), :), 'r');
    style = {'Color', colors(k, :), 'Marker', markers{k}, ...
             'MarkerFaceColor', 'white', 'MarkerSize', 6, 'LineWidth', 1.6};
    curves(k) = plot(fullSweep, group.r, group.error_pct, '-', style{:});
    zoom = group(group.r >= 1 & group.r <= 3.16, :);
    errorbar(nearCutoff, zoom.r, zoom.error_pct, zoom.SE_error_pp, ...
             '-', style{:}, 'CapSize', 5);
end
for ax = [fullSweep nearCutoff]
    yline(ax, -10, '--', 'Color', [0.45 0.45 0.45], 'LineWidth', 1);
    set(ax, 'XScale', 'log', 'Box', 'off', 'TickDir', 'out', 'FontSize', 12);
    xlabel(ax, 'Ratio r = \mu_s'' / \mu_a');
end
title(fullSweep, '(a) Full sweep')
ylabel(fullSweep, 'Signed error (%)')
xlim(fullSweep, [0.008 125])
ylim(fullSweep, [-46 3])
xticks(fullSweep, [0.01 0.1 1 10 100])
xticklabels(fullSweep, {'0.01', '0.1', '1', '10', '100'})
title(nearCutoff, '(b) Near -10%')
xlim(nearCutoff, [0.94 3.4])
ylim(nearCutoff, [-23 -3])
xticks(nearCutoff, [1 1.4 2 3.16])
xticklabels(nearCutoff, {'1', '1.4', '2', '3.16'})
key = legend(fullSweep, curves, compose('g = %.2f', gValues), ...
             'Orientation', 'horizontal', 'Box', 'off');
key.Layout.Tile = 'south';
exportgraphics(fig, outputFile, 'Resolution', 200);
end

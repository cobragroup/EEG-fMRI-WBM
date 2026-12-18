% figure_FF_FB_SC.m — Fig 6: feedforward/feedback long-range patterns and connectivity.
% A = FF, B = FB, C = S.*FF, D = S.*FB, at the default sigmoid (slope 1, offset 0), as in the
% caption; both sigmoid parameters are fitted, but the figure shows the default shape.
% Colormap: slanCM(8,64), the purple map of the structural connectivity panel of Fig 1.
% Output: results/figures/figure_FF_FB_SC.png
clearvars; close all;
run(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'config.m'))

s   = load(fullfile(MODEL_DIR, 'modelCfg.mat'));
H_D = s.modelCfg.CHProxyDiff;   % hierarchy difference matrix
SC  = s.modelCfg.SC;            % structural connectivity (unit-normalized, symmetric)

slope = 1; shift = 0;           % default sigmoid shown in the paper
fprintf('sigmoid slope %.4f offset %.4f\n', slope, shift);
FF = 1./(1+exp(-slope.*(H_D - shift)));
FB = 1 - FF;
FF(logical(eye(size(FF)))) = 0; % no long-range self-connections
FB(logical(eye(size(FB)))) = 0;
SCFF = SC .* FF;
SCFB = SC .* FB;

cm = load(fullfile(BASE_DIR, 'tools', 'colormaps', 'slanCM_8_64.mat'));
cmap = cm.cmap;                 % same purple colormap as Figure 1 SC panel

panels = {FF, FB, SCFF, SCFB};
clims  = {[0 1], [0 1], [0 max(SCFF(:))], [0 max(SCFB(:))]};
titles = {'Feedforward pattern', 'Feedback pattern', ...
          'FF connectivity', 'FB connectivity'};
interp = {'tex','tex','tex','tex'};
letters = {'A','B','C','D'};

fig = figure('visible','off','Units','pixels','Position',[100 100 760 780]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

for k = 1:4
    ax = nexttile;
    imagesc(panels{k}); axis image; colormap(ax, cmap); caxis(clims{k});
    ax.FontSize = 16;                       % tick labels
    cb = colorbar; cb.FontSize = 15;
    title(titles{k}, 'FontSize', 20, 'FontWeight', 'bold', 'Interpreter', interp{k});
    xlabel('from', 'FontSize', 18); ylabel('to', 'FontSize', 18);
    % Panel letter in the top-left corner, matching the rest of the figures
    text(ax, -0.18, 1.08, letters{k}, 'Units', 'normalized', ...
        'FontSize', 24, 'FontWeight', 'bold', 'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'bottom');
end

outPng = fullfile(FIGURES_DIR, 'figure_FF_FB_SC.png');
exportgraphics(fig, outPng, 'Resolution', 300);
fprintf('Saved %s\n', outPng);

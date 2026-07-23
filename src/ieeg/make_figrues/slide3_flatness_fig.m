%% slide3_flatness_fig.m
% SLIDE 3 figure: per-contact pre/post flatness ratio of the isFace kernel,
% both subjects, across three model variants (base / +prevIsFace / +scene split).
% Reads the saved unfold_cascade_face .mat files (needs betaFace, rerpT, channels).

outDir = 'D:\Data\eyetracking_data\ieeg_hga_unfold_face';

% subject -> {label, file} for the three model variants
runs(1).sub = 'NY961';
runs(1).files = { ...
  'base',         fullfile(outDir,'NY961_b2_m1-2-3_cascade_spl4_cut.mat'); ...
  '+prevIsFace',  fullfile(outDir,'NY961_b2_m1-2-3_cascade_spl4_prev_cut.mat'); ...
  '+scene split', fullfile(outDir,'NY961_b2_m1-2-3_cascade_spl4_prev_cut_scene.mat')};
runs(2).sub = 'NY945';
runs(2).files = { ...
  'base',         fullfile(outDir,'NY945_b2_m1-2-3_cascade_spl4_cut.mat'); ...
  '+prevIsFace',  fullfile(outDir,'NY945_b2_m1-2-3_cascade_spl4_prev_cut.mat'); ...
  '+scene split', fullfile(outDir,'NY945_b2_m1-2-3_cascade_spl4_cut_scene.mat')};

% colors (match the deck)
TEAL=[14 124 134]/255; AMBER=[217 138 22]/255; GREY=[174 185 194]/255;
CHAR=[32 39 46]/255; MUT=[81 96 107]/255; RED=[214 69 80]/255;
variantCol = {GREY, TEAL, AMBER};      % base, +prev, +scene
variantOff = [-0.22 0 0.22];           % x-jitter so the 3 dots don't overlap exactly

rmsf  = @(x) sqrt(mean(x.^2,'omitnan'));
ratioOf = @(bf,t) arrayfun(@(i) rmsf(bf(i, t<-0.05)) / rmsf(bf(i, t>0.05 & t<0.5)), 1:size(bf,1));

fig = figure('Color','w','Position',[60 60 1250 470]);
tl  = tiledlayout(1, 2, 'Padding','compact', 'TileSpacing','compact');

for r = 1:numel(runs)
    ax = nexttile; hold(ax,'on'); F = runs(r).files; ch = {};
    for v = 1:size(F,1)
        S = load(F{v,2}, 'betaFace','rerpT','channels');
        t = S.rerpT(:).';  bf = S.betaFace;
        if isempty(ch), ch = cellstr(S.channels); end
        ratio = ratioOf(bf, t);
        scatter(ax, (1:numel(ch))+variantOff(v), ratio, 34, ...
            'MarkerFaceColor', variantCol{v}, 'MarkerEdgeColor','w', ...
            'LineWidth',0.4, 'DisplayName', F{v,1});
    end
    yline(ax, 1.0, '--', 'Color',MUT,   'LineWidth',1.1, 'HandleVisibility','off');
    yline(ax, 0.5, ':',  'Color',AMBER, 'LineWidth',1.1, 'HandleVisibility','off');

    if strcmp(runs(r).sub,'NY945')     % line labels on the roomier panel only
        text(ax, numel(ch)-0.5, 1.02, 'pre = post (noise)', 'Color',MUT, ...
            'FontSize',8.5,'HorizontalAlignment','right','VerticalAlignment','bottom','FontName','Arial');
        text(ax, numel(ch)-0.5, 0.52, 'post-dominant (candidate effect)', 'Color',AMBER, ...
            'FontSize',8.5,'HorizontalAlignment','right','VerticalAlignment','bottom','FontName','Arial');
    end
    if strcmp(runs(r).sub,'NY961')     % highlight the one post-dominant contact
        bi = find(strcmp(ch,'B2-B3'),1);
        S0 = load(F{1,2},'betaFace','rerpT'); rB = ratioOf(S0.betaFace, S0.rerpT(:).'); rB = rB(bi);
        scatter(ax, bi, rB, 120, 'MarkerEdgeColor',RED,'LineWidth',1.4,'HandleVisibility','off');
        text(ax, bi+0.35, rB+0.45, {'B2-B3 (R HPC):','only post-dominant contact'}, ...
            'Color',RED,'FontSize',8.5,'FontWeight','bold','FontName','Arial');
    end
    set(ax,'XTick',1:numel(ch),'XTickLabel',ch,'XTickLabelRotation',90,'FontName','Arial');
    xlim(ax,[0.3 numel(ch)+0.7]); ylim(ax,[0 2.2]); box(ax,'off');
    ylabel(ax,'pre / post RMS  (flatness ratio)','FontName','Arial');
    title(ax, sprintf('%s   (%d bipolar MTL contacts)', runs(r).sub, numel(ch)), ...
        'FontName','Arial','FontWeight','bold');
    legend(ax,'Location','northwest','Box','off','Orientation','horizontal','FontSize',9);
end
title(tl, 'Face vs non-face high-gamma is noise-dominated — and unchanged by every model refinement', ...
    'FontName','Arial','FontWeight','bold');

exportgraphics(fig, fullfile(outDir,'slide3_flatness.png'), 'Resolution',200);
fprintf('wrote %s\n', fullfile(outDir,'slide3_flatness.png'));

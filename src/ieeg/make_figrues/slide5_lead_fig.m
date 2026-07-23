%% slide5_lead_fig.m
% SLIDE 5 figure: NY961 isFace kernel for the "lead" contact B2-B3 (right
% hippocampus, post-dominant) vs a typical noise contact B'1-B'2, with the three
% model variants overlaid and the pre/post windows shaded.
% Reads the saved unfold_cascade_face .mat files (needs betaFace, rerpT, channels).

outDir = 'D:\Data\eyetracking_data\ieeg_hga_unfold_face';
files = { ...
  'base',         fullfile(outDir,'NY961_b2_m1-2-3_cascade_spl4_cut.mat'); ...
  '+prevIsFace',  fullfile(outDir,'NY961_b2_m1-2-3_cascade_spl4_prev_cut.mat'); ...
  '+scene split', fullfile(outDir,'NY961_b2_m1-2-3_cascade_spl4_prev_cut_scene.mat')};

TEAL=[14 124 134]/255; AMBER=[217 138 22]/255; GREY=[174 185 194]/255;
CHAR=[32 39 46]/255; MUT=[81 96 107]/255;
cols = {GREY, TEAL, AMBER};
rmsf = @(x) sqrt(mean(x.^2,'omitnan'));

% load the three model variants
for v = 1:size(files,1)
    S = load(files{v,2}, 'betaFace','rerpT','channels');
    D(v).name = files{v,1};  D(v).t = S.rerpT(:).';  D(v).bf = S.betaFace;  D(v).ch = cellstr(S.channels);
end

% panel spec: {channel, title, showLegend}
panels = { ...
  'B2-B3',   'NY961 · B2-B3 (right hippocampus) — the one lead',       true; ...
  'B''1-B''2','NY961 · B''1-B''2 (hippocampus) — a typical channel',   false};

fig = figure('Color','w','Position',[60 60 1150 420]);
tl  = tiledlayout(1, 2, 'Padding','compact', 'TileSpacing','compact');

for p = 1:size(panels,1)
    ax = nexttile; hold(ax,'on'); name = panels{p,1}; t = D(1).t;
    % y-range across the three traces, padded
    idx = cellfun(@(C) find(strcmp(C,name),1), {D.ch});
    allv = [D(1).bf(idx(1),:), D(2).bf(idx(2),:), D(3).bf(idx(3),:)];
    yl = [min(allv) max(allv)] + [-1 1]*0.08*range(allv);
    % shaded pre / post windows (drawn first, behind the traces)
    patch(ax,[t(1) -0.05 -0.05 t(1)],[yl(1) yl(1) yl(2) yl(2)],GREY,'FaceAlpha',0.12,'EdgeColor','none','HandleVisibility','off');
    patch(ax,[0.05 0.5 0.5 0.05],   [yl(1) yl(1) yl(2) yl(2)],TEAL,'FaceAlpha',0.10,'EdgeColor','none','HandleVisibility','off');
    for v = 1:3
        plot(ax, D(v).t, D(v).bf(idx(v),:), 'Color',cols{v}, 'LineWidth',1.2+0.2*(v==3), 'DisplayName',D(v).name);
    end
    xline(ax, 0, ':', 'Color',CHAR, 'LineWidth',1.2, 'HandleVisibility','off');
    yline(ax, 0, '-', 'Color',GREY, 'LineWidth',0.8, 'HandleVisibility','off');
    ratio = rmsf(D(1).bf(idx(1), t<-0.05)) / rmsf(D(1).bf(idx(1), t>0.05 & t<0.5));
    title(ax, {panels{p,2}, sprintf('flatness ratio = %.2f', ratio)}, 'FontName','Arial','FontWeight','bold');
    xlabel(ax,'time from fixation onset (s)','FontName','Arial');
    if panels{p,3}
        ylabel(ax,'face − non-face high-gamma (a.u.)','FontName','Arial');
        legend(ax,'Location','northwest','Box','off','FontSize',8.5);
    end
    xlim(ax,[t(1) t(end)]); ylim(ax,yl); box(ax,'off'); set(ax,'FontName','Arial');
end
title(tl, 'What "post-dominant" vs "noise" looks like — and how stable it is across models', ...
    'FontName','Arial','FontWeight','bold');

exportgraphics(fig, fullfile(outDir,'slide5_lead.png'), 'Resolution',200);
fprintf('wrote %s\n', fullfile(outDir,'slide5_lead.png'));

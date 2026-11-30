function tc_fig(spec, tgrid, TC, S, figdir, name)
%QSP.TC_FIG  Two-panel time-course figure for the six states (legend below the panels).
h = qsp.fig(4.2);
P = {[0.10 0.34 0.37 0.52], [0.59 0.34 0.37 0.52]};
for k = 1:size(spec,1)
    ax = subplot(1,2,k); hold(ax,'on');
    hl = [];
    for s = 1:S.n
        hl(end+1) = plot(ax, tgrid, TC{s}(:,spec{k,1}), 'Color', S.colors(s,:), 'LineWidth', 1.5); %#ok<AGROW>
    end
    xlabel(ax, 'Model time (h)'); ylabel(ax, spec{k,2});
    set(ax, 'XLim', [0 tgrid(end)]);
    yl = get(ax,'YLim'); set(ax,'YLim',[0 yl(2)]);
    th = spec{k,3}; for j = 1:numel(th), qsp.hline(ax, th(j), spec{k,4}{j}); end
    qsp.pos(ax, P{k}); qsp.letter(ax, char('A'+k-1));
    if k == 1, qsp.bottom_legend(ax, hl, S.labels, 3, [0.01 0.12]); end
end
qsp.save_fig(h, figdir, name);
end

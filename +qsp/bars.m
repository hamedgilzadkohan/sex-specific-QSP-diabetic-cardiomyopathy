function bars(ax, vals, S, ylab, ttl)
%QSP.BARS  Six-state bar chart with state colors and labels.
hold(ax, 'on');
for s = 1:S.n
    bar(ax, s, vals(s), 0.7, 'FaceColor', S.colors(s,:), 'EdgeColor', [0 0 0], 'LineWidth', 0.5);
end
set(ax, 'XTick', 1:S.n, 'XTickLabel', S.labels, 'XLim', [0.4 S.n+0.6]);
if exist('OCTAVE_VERSION','builtin') == 0
    set(ax, 'XTickLabelRotation', 45);
end
ylabel(ax, ylab);
if nargin > 4 && ~isempty(ttl), title(ax, ttl, 'FontWeight', 'normal'); end
yl = get(ax, 'YLim'); set(ax, 'YLim', [0 max(yl(2), 1.15*max(vals))]);
end

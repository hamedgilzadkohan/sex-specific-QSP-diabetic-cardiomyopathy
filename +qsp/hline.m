function hline(ax, y, style, label)
%QSP.HLINE  Horizontal reference line distinguished by line style (not color).
%   style: '--' normal/upper limit, ':' CMD, '-.' severe / model threshold.
%   Drawn in gray so that clinical reference thresholds are visually distinct
%   from the modeled outputs, which are drawn in black or in state colors.
if nargin < 3, style = '--'; end
xl = get(ax, 'XLim');
line(ax, xl, [y y], 'Color', [0.45 0.45 0.45], 'LineStyle', style, 'LineWidth', 1.0, ...
     'HandleVisibility', 'off');
if nargin > 3 && ~isempty(label)
    text(ax, xl(2), y, [' ' label], 'FontSize', 10, 'Color', [0.45 0.45 0.45], 'VerticalAlignment', 'bottom', ...
         'HorizontalAlignment', 'right', 'Clipping', 'on');
end
end

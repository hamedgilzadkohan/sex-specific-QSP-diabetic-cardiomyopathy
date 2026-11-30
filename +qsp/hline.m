function hline(ax, y, style, label)
%QSP.HLINE  Horizontal reference line distinguished by line style (not color).
%   style: '--' normal/upper limit, ':' CMD, '-.' severe / model threshold.
if nargin < 3, style = '--'; end
xl = get(ax, 'XLim');
line(ax, xl, [y y], 'Color', [0 0 0], 'LineStyle', style, 'LineWidth', 1.0, ...
     'HandleVisibility', 'off');
if nargin > 3 && ~isempty(label)
    text(ax, xl(2), y, [' ' label], 'FontSize', 10, 'VerticalAlignment', 'bottom', ...
         'HorizontalAlignment', 'right', 'Clipping', 'on');
end
end

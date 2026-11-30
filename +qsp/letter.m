function letter(ax, L)
%QSP.LETTER  Add a bold panel letter (A, B, ...) above the top-left corner of an axes.
%   The letter is a figure-level annotation, so it is never clipped. If the axes
%   reach above 88% of the figure height, they are shortened to leave room.
fig = ancestor(ax, 'figure');
set(ax, 'Units', 'normalized');
pos = get(ax, 'Position');
top = 0.88;
if pos(2) + pos(4) > top
    pos(4) = top - pos(2);
    set(ax, 'Position', pos);
end
x = max(0.005, pos(1) - 0.075);
y = pos(2) + pos(4) + 0.01;
annotation(fig, 'textbox', [x, y, 0.06, 0.06], 'String', L, 'LineStyle', 'none', ...
    'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'bottom', 'Margin', 1, 'FitBoxToText', 'off');
end

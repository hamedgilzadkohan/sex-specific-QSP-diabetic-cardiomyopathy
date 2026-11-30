function lg = bottom_legend(ax, handles, labels, ncol, ybox)
%QSP.BOTTOM_LEGEND  Legend placed below all panels, centered, so it never covers data.
%   ybox = [bottom height] of the legend box in normalized figure units.
lg = legend(ax, handles, labels, 'Box', 'off', 'FontSize', 9, 'Orientation', 'horizontal');
try, set(lg, 'NumColumns', ncol); catch, end   % NumColumns: MATLAB R2018a+
set(lg, 'Units', 'normalized', 'Position', [0.08 ybox(1) 0.84 ybox(2)]);
end

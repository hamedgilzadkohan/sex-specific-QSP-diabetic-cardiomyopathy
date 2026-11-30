function [y, ok] = morris_eval(P0, names, x, y0, outnames)
%QSP.MORRIS_EVAL  Evaluate the model at a Morris design point.
%   Factor levels x (0-1) map to multipliers 2^(2x-1), i.e., 0.5x to 2x nominal.
P = P0;
for i = 1:numel(names)
    P.(names{i}) = P0.(names{i}) * 2^(2*x(i) - 1);
end
P = qsp.bound_state(P);   % bounded fractions stay <= 1.0
[yy, info] = qsp.steady(P, y0);
ok = info.ok;
o = qsp.outputs(yy);
y = cellfun(@(k) o.(k), outnames);
if ~ok, y = nan(size(y)); end
end

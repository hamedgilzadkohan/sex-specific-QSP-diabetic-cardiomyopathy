function q = pct(x, p)
%QSP.PCT  Percentiles without the Statistics Toolbox (same rule as MATLAB prctile).
%   q = qsp.pct(x, p) for vector x (NaNs removed) and percentiles p (0-100).
%   Sorted value i is placed at percentile 100*(i-0.5)/n; linear interpolation
%   between points; values outside the range take the minimum or maximum.
x = sort(x(isfinite(x(:))));
n = numel(x);
q = nan(size(p));
if n == 0, return; end
if n == 1, q(:) = x; return; end
pos = 100*((1:n)' - 0.5)/n;
for k = 1:numel(p)
    if p(k) <= pos(1), q(k) = x(1);
    elseif p(k) >= pos(end), q(k) = x(end);
    else, q(k) = interp1(pos, x, p(k));
    end
end
end

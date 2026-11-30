function [yss, info] = steady(P, y0, tol)
%QSP.STEADY  Integrate the coupled model until it reaches steady state.
%   [yss, info] = qsp.steady(P) starts from P.y0; qsp.steady(P, y0) starts
%   from y0. Integration continues in 1,000-h blocks until the convergence
%   criterion  max_i |dy_i/dt| / max(|y_i|, 1e-3) < tol  (default 1e-7 per h)
%   is met, up to 20,000 h. Solver: ode15s, RelTol 1e-8, AbsTol 1e-10,
%   no MaxStep (if ode15s fails, it is retried once with AbsTol 1e-8 and the
%   retry is recorded in info.warning).
%
%   A result is accepted (info.ok = true) only if ALL of the following hold:
%     - every integration block reached its end time (no early solver stop),
%     - all states are finite,
%     - no solver warning was issued in any block,
%     - the terminal residual is below tol (info.converged).
%
%   info.ok         true/false (use this to accept or reject a run)
%   info.converged  terminal residual < tol
%   info.residual   final value of the convergence criterion (h^-1)
%   info.t_end      total simulated time (h)
%   info.reached    true if every block reached its requested end time
%   info.finite     true if all states are finite
%   info.warning    text of any solver warning or retry ('' if none)
if nargin < 2 || isempty(y0), y0 = P.y0; end
if nargin < 3 || isempty(tol), tol = 1e-7; end
[opts, solver] = qsp.solver_opts();
f = @(t,y) qsp.rhs(t,y,P);
y = y0(:); t_total = 0; block = 1000; tmax = 20000;
info.ok = false; info.converged = false; info.residual = NaN; info.warning = '';
info.reached = true; info.finite = true;
while t_total < tmax
    lastwarn('');
    try
        [T, Y] = solver(f, [0 block], y, opts);
    catch err
        info.warning = ['retry: ' err.message];
        lastwarn('');
        [T, Y] = solver(f, [0 block], y, odeset(opts, 'AbsTol', 1e-8));
    end
    [msg, ~] = lastwarn;
    if ~isempty(msg), info.warning = strtrim([info.warning ' ' msg]); end
    if isempty(T) || abs(T(end) - block) > 1e-6*block
        info.reached = false;
        info.warning = strtrim([info.warning ' integration stopped before block end']);
    end
    y = Y(end,:)';
    t_total = t_total + block;
    if any(~isfinite(y)), info.finite = false; break; end
    if ~info.reached, break; end
    r = max(abs(f(0,y)) ./ max(abs(y), 1e-3));
    info.residual = r;
    if r < tol, info.converged = true; break; end
end
info.t_end = t_total;
info.ok = info.converged && info.reached && info.finite && isempty(info.warning);
yss = y;
end

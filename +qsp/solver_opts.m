function [opts, solver] = solver_opts()
%QSP.SOLVER_OPTS  Solver and settings used for every simulation in v2.0.
%   MATLAB: ode15s, RelTol 1e-8, AbsTol 1e-10 (no MaxStep).
%   GNU Octave (used only to test the code; its ode15s is a different
%   implementation that fails on this model): ode45, RelTol 1e-8, AbsTol 1e-10.
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
if exist('OCTAVE_VERSION', 'builtin')
    solver = @ode45;
else
    solver = @ode15s;
end
end

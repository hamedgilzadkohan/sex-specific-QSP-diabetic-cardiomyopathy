%% Script1_Baseline.m  --  Six-state steady states and baseline figures (model v2.0)
%  Produces: Baseline_SteadyState.csv, Baseline_TimeCourses.mat,
%            Figure_4, Figure_S5, Figure_S6, Figure_S7, Figure_S8, Figure_S11
%  Steady states: coupled 19-equation model integrated to convergence
%  (qsp.steady; criterion max|dy/dt|/max(|y|,1e-3) < 1e-7 per h).
%  Time courses (Figures S7-S8): coupled model from the Table S1C initial
%  conditions, model time 0-500 h (model time is not calibrated to clinical time).
if ~exist('outdir','var'), outdir = fullfile(pwd,'results'); end
if ~exist(outdir,'dir'), mkdir(outdir); end
figdir = fullfile(outdir,'figures');
S = qsp.states();
fprintf('\n== Script1_Baseline ==\n');

%% Steady states
Y = zeros(19, S.n); INFO = cell(1, S.n);
for s = 1:S.n
    P = qsp.params(S.ids{s});
    [Y(:,s), INFO{s}] = qsp.steady(P);
    if ~INFO{s}.ok
        error('qsp:baseline', '%s steady state rejected (converged %d, reached %d, finite %d, warning "%s")', ...
            S.labels{s}, INFO{s}.converged, INFO{s}.reached, INFO{s}.finite, INFO{s}.warning);
    end
end
ref = Y(:,1);   % F-Pre-H reference
O = cell(1,S.n);
for s = 1:S.n, O{s} = qsp.outputs(Y(:,s), ref); end

vn = qsp.var_names();
hdr = [{'State'}, vn, {'PGC1a_rel','Mito_pct','ROS_rel','CMD_L3','CMD_ME','Class', ...
        'Converged','Residual_per_h','T_end_h','Solver_warning'}];
rows = cell(S.n, numel(hdr));
for s = 1:S.n
    o = O{s};
    r = [{S.labels{s}}, num2cell(Y(:,s)'), {o.PGC1a_rel, o.Mito_pct, o.ROS_rel, ...
         o.CMD_L3, o.CMD_ME, o.Class, INFO{s}.converged, INFO{s}.residual, ...
         INFO{s}.t_end, INFO{s}.warning}];
    rows(s,:) = r;
    fprintf('%-12s CFR %.3f  IMR %.1f U  E/e'' %.2f  Cer %.2f uM  PGC-1a %.2f x  %s  (accepted %d, residual %.1e/h)\n', ...
        S.labels{s}, o.CFR, o.IMR, o.Ee, o.Cer, o.PGC1a_rel, o.Class, INFO{s}.ok, INFO{s}.residual);
end
qsp.write_csv(fullfile(outdir,'Baseline_SteadyState.csv'), hdr, rows);

%% Time courses from the Table S1C initial conditions (coupled model)
[opts, solver] = qsp.solver_opts();
tgrid = (0:1:500)';
TC = cell(1,S.n);
for s = 1:S.n
    P = qsp.params(S.ids{s});
    [~, Yt] = solver(@(t,y) qsp.rhs(t,y,P), tgrid, P.y0, opts);
    TC{s} = Yt;
end
save(fullfile(outdir,'Baseline_TimeCourses.mat'), 'tgrid', 'TC', 'Y', 'S');

gv = @(name) cellfun(@(o) o.(name), O);

%% Figure 4 -- integrated three-layer baseline phenotype (3 x 3)
h = qsp.fig(8.2);
spec = { 'PGC1a_rel','PGC-1\alpha (fold F-Pre-H)', [], {};
         'Mito_pct', 'Mito density (% F-Pre-H)', [], {};
         'dPsi',     '\Delta\Psi_m (model units)', [], {};
         'Cer',      'Ceramide (\muM)', 6, {'-.'};
         'ColX',     'Collagen X-link (model units)', [], {};
         'Ee',       'E/e'' (model units)', [14 15], {':','--'};
         'CFR',      'CFR (model)', [2.5 2.0 1.5], {'--',':','-.'};
         'IMR',      'IMR (model U)', [25 40], {'--','-.'};
         'CMD_L3',   'Layer 3 composite index', [], {} };
L = 'ABCDEFGHI';
for k = 1:9
    ax = subplot(3,3,k);
    qsp.bars(ax, gv(spec{k,1}), S, spec{k,2}, '');
    th = spec{k,3};
    for j = 1:numel(th), qsp.hline(ax, th(j), spec{k,4}{j}); end
    qsp.letter(ax, L(k));
end
qsp.save_fig(h, figdir, 'Figure_4_Baseline_Three_Layer_Phenotype');

%% Figure S5 -- Layer 1 steady states
h = qsp.fig(6.5);
spec = { 'ERb','ER\beta fractional activity'; 'PGC1a_rel','PGC-1\alpha (fold F-Pre-H)';
         'Mito_pct','Mito density (% F-Pre-H)'; 'ROS_rel','ROS (fold F-Pre-H)';
         'MnSOD','MnSOD (model units)'; 'dPsi','\Delta\Psi_m (model units)' };
for k = 1:6
    ax = subplot(2,3,k); qsp.bars(ax, gv(spec{k,1}), S, spec{k,2}, ''); qsp.letter(ax, L(k));
end
qsp.save_fig(h, figdir, 'Figure_S5_Layer1_SteadyState');

%% Figure S6 -- Layer 2 steady states
h = qsp.fig(6.5);
spec = { 'AMPK','AMPK (model units)', [], {}; 'FAO','FAO (model units)', [], {};
         'GlucOx','Glucose oxid. (model units)', [], {}; 'Cer','Ceramide (\muM)', 6, {'-.'};
         'ColX','Collagen X-link (model units)', [], {}; 'Ee','E/e'' (model units)', [14 15], {':','--'} };
for k = 1:6
    ax = subplot(2,3,k); qsp.bars(ax, gv(spec{k,1}), S, spec{k,2}, '');
    th = spec{k,3}; for j = 1:numel(th), qsp.hline(ax, th(j), spec{k,4}{j}); end
    qsp.letter(ax, L(k));
end
qsp.save_fig(h, figdir, 'Figure_S6_Layer2_SteadyState');

%% Figures S7 and S8 -- time courses
tc_spec = { 13, 'E/e'' (model units)', [14 15], {':','--'};
            11, 'Ceramide (\muM)', 6, {'-.'} };
qsp.tc_fig(tc_spec, tgrid, TC, S, figdir, 'Figure_S7_Layer2_TimeCourses');
tc_spec = { 17, 'CFR (model)', [2.5 2.0 1.5], {'--',':','-.'};
            18, 'IMR (model U)', [25 40], {'--','-.'} };
qsp.tc_fig(tc_spec, tgrid, TC, S, figdir, 'Figure_S8_Layer3_TimeCourses');

%% Figure S11 -- Layer 3 steady states
h = qsp.fig(6.5);
spec = { 'NO','NO (\muM)', [], {}; 'ET1','ET-1 (model units)', [], {};
         'MRes','Microvasc. resistance (model units)', [], {};
         'CFR','CFR (model)', [2.5 2.0 1.5], {'--',':','-.'}; 'IMR','IMR (model U)', [25 40], {'--','-.'};
         'WS','Wall stress (model units)', [], {} };
for k = 1:6
    ax = subplot(2,3,k); qsp.bars(ax, gv(spec{k,1}), S, spec{k,2}, '');
    th = spec{k,3}; for j = 1:numel(th), qsp.hline(ax, th(j), spec{k,4}{j}); end
    qsp.letter(ax, L(k));
end
qsp.save_fig(h, figdir, 'Figure_S11_Layer3_SteadyState');
fprintf('Script1_Baseline done.\n');


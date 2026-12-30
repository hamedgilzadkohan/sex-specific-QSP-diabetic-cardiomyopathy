%% Script4_MonteCarlo.m  --  Parameter-uncertainty analysis (model v2.0)
%  Multiplicative log-normal factors with median 1: m = exp(s*z), s = sqrt(log(1+CV^2)),
%  z ~ N(0,1). The 62 shared rate constants use CV_kin; the 11 state-specific
%  parameters use CV_state. The reference constants dPsi_ref and CFR_max are fixed
%  (not sampled), so all uncertainty intervals are conditional on them; CFR_max is
%  the largest local CFR driver. After sampling, the bounded fractions
%  eNOS_activity, vasc_estrogen and estrogen_prot are capped at 1.0
%  (qsp.bound_state).
%  Designs (N = 1,000 draws per state each):
%    'paired'      - primary. Draw j uses the SAME rate-constant factors in all six
%                    states (common random numbers); state-specific factors are
%                    drawn separately for each state. CV_kin 20%, CV_state 15%.
%    'independent' - every state draws all factors independently (as in v1.1).
%    'paired_cv50' - paired design with CV 50% for all sampled parameters.
%  Each run starts from the state's nominal steady state and is integrated to
%  convergence. Runs failing any qsp.steady check (early solver stop, non-finite
%  state, solver warning, residual above tolerance) are recorded as NaN and
%  counted; they are never replaced by nominal values. Each run's diagnostics
%  (accepted, converged, residual, simulated time) are exported in MC_Raw.csv.
%  No toolbox is required (randn, base-MATLAB percentiles via qsp.pct).
%  Produces: MC_Raw.csv, MC_Summary.csv, MC_Comparison.csv, Figure_S1, Figure_S2
if ~exist('outdir','var'), outdir = fullfile(pwd,'results'); end
if ~exist(outdir,'dir'), mkdir(outdir); end
if ~exist('quick','var'), quick = false; end
figdir = fullfile(outdir,'figures');
S = qsp.states();
fprintf('\n== Script4_MonteCarlo ==\n');
N = 1000; if quick, N = 6; end
rate = qsp.param_names('rate'); st = qsp.param_names('state');
nR = numel(rate); nS = numel(st);
designs = {'paired', 0.20, 0.15; 'independent', 0.20, 0.15; 'paired_cv50', 0.50, 0.50};
out = {'CFR','IMR','Ee','PGC1a','Cer','CMD_ME'}; nO = numel(out);

% nominal parameters and steady states
P0 = cell(1,S.n); Y0 = zeros(19,S.n);
for s = 1:S.n
    P0{s} = qsp.params(S.ids{s}); [Y0(:,s), info0] = qsp.steady(P0{s});
    if ~info0.ok, error('qsp:initial', '%s untreated steady state rejected', S.labels{s}); end
end
NOM = zeros(S.n, nO);
for s = 1:S.n, o = qsp.outputs(Y0(:,s)); NOM(s,:) = cellfun(@(k) o.(k), out); end

MC = struct();
rng(42, 'twister');
for d = 1:size(designs,1)
    dname = designs{d,1}; sk = sqrt(log(1 + designs{d,2}^2)); ss = sqrt(log(1 + designs{d,3}^2));
    paired = ~strcmp(dname, 'independent');
    X = nan(N, nO, S.n); nfail = zeros(1,S.n);
    DG = nan(N, 4, S.n);   % accepted, converged, residual, t_end
    for j = 1:N
        zk_shared = randn(1, nR);
        for s = 1:S.n
            if paired, zk = zk_shared; else, zk = randn(1, nR); end
            zs = randn(1, nS);
            P = P0{s};
            for i = 1:nR, P.(rate{i}) = P.(rate{i}) * exp(sk*zk(i)); end
            for i = 1:nS, P.(st{i})   = P.(st{i})   * exp(ss*zs(i)); end
            P = qsp.bound_state(P);   % bounded fractions capped at 1.0
            try
                [y, info] = qsp.steady(P, Y0(:,s));
                ok = info.ok;
                DG(j,:,s) = [ok, info.converged, info.residual, info.t_end];
            catch
                ok = false; DG(j,:,s) = [0 0 NaN NaN];
            end
            if ok
                o = qsp.outputs(y); X(j,:,s) = cellfun(@(k) o.(k), out);
            else
                nfail(s) = nfail(s) + 1;
            end
        end
        if mod(j, 100) == 0, fprintf('  %s: %d/%d draws\n', dname, j, N); end
    end
    MC.(dname).X = X; MC.(dname).nfail = nfail; MC.(dname).DG = DG;
    fprintf('  %s: failed/non-converged runs per state: %s\n', dname, mat2str(nfail));
end
save(fullfile(outdir,'MC_Results.mat'), 'MC', 'designs', 'out', 'NOM', 'N');   % full-precision source for all MC statistics

%% Raw output
hdr = [{'Design','State','Draw'}, out, {'Accepted','Converged','Residual_per_h','T_end_h'}];
rows = {};
for d = 1:size(designs,1)
    X = MC.(designs{d,1}).X; DG = MC.(designs{d,1}).DG;
    for s = 1:S.n, for j = 1:N
        rows(end+1,:) = [{designs{d,1}, S.labels{s}, j}, num2cell(X(j,:,s)), num2cell(DG(j,:,s))]; %#ok<SAGROW>
    end, end
end
qsp.write_csv(fullfile(outdir,'MC_Raw.csv'), hdr, rows);

%% Summary statistics
hdr = {'Design','State','Output','Nominal','Median','P2.5','P97.5','P25','P75','N_valid','N_failed', ...
       'Frac_CFR_lt_1.5','Frac_SevereCMD','Class_of_median'};
rows = {};
for d = 1:size(designs,1)
    X = MC.(designs{d,1}).X;
    for s = 1:S.n
        cfr = X(:,1,s); imr = X(:,2,s); v = isfinite(cfr) & isfinite(imr);
        fsev = mean(cfr(v) < 1.5 | imr(v) > 40);
        for k = 1:nO
            x = X(:,k,s); q = qsp.pct(x, [50 2.5 97.5 25 75]);
            cls = '';
            if k == 1, cls = qsp.classify(q(1), qsp.pct(imr, 50)); end
            rows(end+1,:) = {designs{d,1}, S.labels{s}, out{k}, NOM(s,k), q(1), q(2), q(3), q(4), q(5), ...
                sum(isfinite(x)), MC.(designs{d,1}).nfail(s), mean(cfr(v) < 1.5), fsev, cls}; %#ok<SAGROW>
        end
    end
end
qsp.write_csv(fullfile(outdir,'MC_Summary.csv'), hdr, rows);

%% F-Post-T2DM vs M-T2DM comparison
F = 4; M = 6;
hdr = {'Design','Output','F_median','M_median','UI95_overlap','IQR_overlap','Dominance_pct','Dominance_definition'};
rows = {};
for d = 1:size(designs,1)
    X = MC.(designs{d,1}).X; paired = ~strcmp(designs{d,1}, 'independent');
    for k = 1:2
        xf = X(:,k,F); xm = X(:,k,M);
        uf = qsp.pct(xf,[2.5 97.5]); um = qsp.pct(xm,[2.5 97.5]);
        qf = qsp.pct(xf,[25 75]);    qm = qsp.pct(xm,[25 75]);
        uio = max(uf(1),um(1)) <= min(uf(2),um(2));
        iqo = max(qf(1),qm(1)) <= min(qf(2),qm(2));
        if k == 1, worse = @(a,b) a < b; lab = 'F-Post-T2DM lower CFR';
        else,      worse = @(a,b) a > b; lab = 'F-Post-T2DM higher IMR'; end
        if paired
            v = isfinite(xf) & isfinite(xm);
            dom = 100*mean(worse(xf(v), xm(v))); def = [lab ', matched draws'];
        else
            a = xf(isfinite(xf)); b = xm(isfinite(xm));
            dom = 100*mean(mean(worse(a(:), b(:)'))); def = [lab ', all pairs'];
        end
        rows(end+1,:) = {designs{d,1}, out{k}, qsp.pct(xf,50), qsp.pct(xm,50), uio, iqo, dom, def}; %#ok<SAGROW>
        fprintf('  %-12s %s: F median %.3f, M median %.3f, 95%%UI overlap %d, IQR overlap %d, %s %.1f%%\n', ...
            designs{d,1}, out{k}, qsp.pct(xf,50), qsp.pct(xm,50), uio, iqo, def, dom);
    end
end
qsp.write_csv(fullfile(outdir,'MC_Comparison.csv'), hdr, rows);

%% Figure S1 -- distributions (paired design): exact IQR box, 2.5-97.5 whiskers, median, nominal
X = MC.paired.X;
labs = {'CFR (model)','IMR (model U)','E/e'' (model units)','PGC-1\alpha (model units)','Ceramide (\muM)','Multi-endpoint index'};
thr  = {[2.5 2.0 1.5], [25 40], [14 15], [], 6, 1.5};
sty  = {{'--',':','-.'}, {'--','-.'}, {':','--'}, {}, {'-.'}, {'-.'}};
h = qsp.fig(6.8);
for k = 1:nO
    ax = subplot(2,3,k); hold(ax,'on');
    for s = 1:S.n
        q = qsp.pct(X(:,k,s), [2.5 25 50 75 97.5]); c = S.colors(s,:);
        plot(ax, [s s], [q(1) q(2)], '-', 'Color', [0 0 0], 'LineWidth', 0.75);
        plot(ax, [s s], [q(4) q(5)], '-', 'Color', [0 0 0], 'LineWidth', 0.75);
        if q(4) > q(2)
            patch(ax, [s-0.3 s+0.3 s+0.3 s-0.3], [q(2) q(2) q(4) q(4)], c, 'EdgeColor', [0 0 0], 'LineWidth', 0.5);
        end
        plot(ax, [s-0.3 s+0.3], [q(3) q(3)], '-', 'Color', [0 0 0], 'LineWidth', 1.75);
        plot(ax, s, NOM(s,k), 'd', 'MarkerSize', 5, 'MarkerFaceColor', [1 1 1], 'MarkerEdgeColor', [0 0 0]);
    end
    set(ax,'XTick',1:S.n,'XTickLabel',S.labels,'XLim',[0.4 S.n+0.6]);
    if exist('OCTAVE_VERSION','builtin') == 0, set(ax,'XTickLabelRotation',45); end
    yl = get(ax,'YLim'); set(ax,'YLim',[0 yl(2)]);
    t = thr{k}; for j = 1:numel(t), qsp.hline(ax, t(j), sty{k}{j}); end
    ylabel(ax, labs{k}); qsp.letter(ax, char('A'+k-1));
end
qsp.save_fig(h, figdir, 'Figure_S1_MonteCarlo_Distributions');

%% Figure S2 -- median, IQR and 95% UI for CFR and IMR (paired design)
h = qsp.fig(4.0);
PA = {[0.10 0.28 0.37 0.58], [0.59 0.28 0.37 0.58]};
for k = 1:2
    ax = subplot(1,2,k); hold(ax,'on');
    for s = 1:S.n
        q = qsp.pct(X(:,k,s), [2.5 25 50 75 97.5]); c = S.colors(s,:);
        plot(ax, [s s], [q(1) q(5)], '-', 'Color', c, 'LineWidth', 1.25);
        plot(ax, [s s], [q(2) q(4)], '-', 'Color', c, 'LineWidth', 5);
        plot(ax, s, q(3), 'o', 'MarkerSize', 6, 'MarkerFaceColor', [1 1 1], 'MarkerEdgeColor', [0 0 0]);
    end
    set(ax,'XTick',1:S.n,'XTickLabel',S.labels,'XLim',[0.4 S.n+0.6]);
    if exist('OCTAVE_VERSION','builtin') == 0, set(ax,'XTickLabelRotation',45); end
    yl = get(ax,'YLim'); set(ax,'YLim',[0 yl(2)]);
    if k == 1, ylabel(ax,'CFR (model)'); qsp.hline(ax,2.5,'--'); qsp.hline(ax,2.0,':'); qsp.hline(ax,1.5,'-.');
    else, ylabel(ax,'IMR (model U)'); qsp.hline(ax,25,'--'); qsp.hline(ax,40,'-.'); end
    qsp.pos(ax, PA{k}); qsp.letter(ax, char('A'+k-1));
end
qsp.save_fig(h, figdir, 'Figure_S2_MonteCarlo_Intervals');
fprintf('Script4_MonteCarlo done.\n');

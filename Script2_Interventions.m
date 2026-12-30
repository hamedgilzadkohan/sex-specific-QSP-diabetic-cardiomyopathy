%% Script2_Interventions.m  --  Mechanism-based intervention scenarios (model v2.0)
%  Seven arms (vehicle, SGLT2i, GLP-1 RA, estradiol scenario E2, ARNI, S+E2, S+G) in all six states.
%  Each treated run starts from that state's untreated steady state, applies the
%  multipliers in qsp.drugs (Supplement Table S3) at t = 0, and is integrated to the
%  new steady state (qsp.steady). Vehicle = untreated steady state.
%  The E2 arm is an estrogen-pathway counterfactual, not a clinical therapy, in
%  F-Pre-T2DM and in the male states. All arms use nominal parameters only (their
%  uncertainty is not quantified). Bounded fractions are capped at 1.0.
%  Equal-increment check (Supplemental Table S11): the E2 scenario is repeated
%  in F-Post-T2DM and M-T2DM with the eNOS_activity and vasc_estrogen effects
%  given as equal ABSOLUTE increments (those of F-Post-T2DM, then those of
%  M-T2DM) instead of state-proportional multipliers.
%  Produces: Interventions_Results.csv, Interventions_EqualIncrement.csv,
%            Figure_1, Figure_2, Figure_3, Figure_S3, Figure_S4
if ~exist('outdir','var'), outdir = fullfile(pwd,'results'); end
if ~exist(outdir,'dir'), mkdir(outdir); end
figdir = fullfile(outdir,'figures');
S = qsp.states(); D = qsp.drugs(); nA = numel(D);
fprintf('\n== Script2_Interventions ==\n');

%% Steady states for every arm and state
R = struct([]); Yss = zeros(19,S.n);
for s = 1:S.n
    P0 = qsp.params(S.ids{s});
    [Yss(:,s), info0] = qsp.steady(P0);
    if ~info0.ok, error('qsp:initial', '%s untreated steady state rejected', S.labels{s}); end
    for a = 1:nA
        Pd = qsp.apply_drug(P0, D(a));
        [yd, info] = qsp.steady(Pd, Yss(:,s));
        if ~info.ok
            error('qsp:interventions', '%s / %s steady state rejected (converged %d, reached %d, finite %d, warning "%s")', ...
                S.labels{s}, D(a).abbrev, info.converged, info.reached, info.finite, info.warning);
        end
        o = qsp.outputs(yd);
        R(a,s).o = o; R(a,s).info = info;
    end
end
ref = Yss(:,1);
hdr = {'Arm','Abbrev','State','CFR','IMR_U','Ee','PGC1a_rel','Cer_uM','NO_uM', ...
       'CMD_ME','CMD_L3','Class','CFR_responder_ge2.5','IMR_responder_le25', ...
       'dCFR','dCFR_pct','dIMR_U','dIMR_pct','dEe','dEe_pct','Converged','Residual_per_h'};
rows = {};
for s = 1:S.n
    v = R(1,s).o;
    for a = 1:nA
        o = R(a,s).o;
        rows(end+1,:) = {D(a).name, D(a).abbrev, S.labels{s}, o.CFR, o.IMR, o.Ee, ...
            o.PGC1a/ref(3), o.Cer, o.NO, o.CMD_ME, o.CMD_L3, o.Class, o.CFR >= 2.5, o.IMR <= 25, ...
            o.CFR - v.CFR, 100*(o.CFR/v.CFR - 1), o.IMR - v.IMR, 100*(o.IMR/v.IMR - 1), ...
            o.Ee - v.Ee, 100*(o.Ee/v.Ee - 1), R(a,s).info.converged, R(a,s).info.residual}; %#ok<SAGROW>
    end
end
qsp.write_csv(fullfile(outdir,'Interventions_Results.csv'), hdr, rows);
for s = [2 4 6]
    fprintf('%s:\n', S.labels{s});
    for a = 1:nA
        o = R(a,s).o; v = R(1,s).o;
        fprintf('  %-8s CFR %.3f (%+.1f%%)  IMR %.1f U (%+.1f%%)  E/e'' %.2f  %s\n', D(a).abbrev, ...
            o.CFR, 100*(o.CFR/v.CFR-1), o.IMR, 100*(o.IMR/v.IMR-1), o.Ee, o.Class);
    end
end

%% Equal absolute increments (Supplemental Table S11)
%  Proportional multipliers give a smaller absolute increase where the baseline
%  value is lower. Here the eNOS_activity (x1.50) and vasc_estrogen (x1.60) effects
%  of the E2 scenario are replaced by fixed absolute increments; all other E2
%  multipliers are unchanged.
fm = [4 6];   % F-Post-T2DM, M-T2DM
d4 = D(4); dm = rmfield(d4.m, {'eNOS_activity','vasc_estrogen'});
hdr = {'Increment_source','State','d_eNOS_activity','d_vasc_estrogen','CFR_untreated','CFR_E2','dCFR_pct','IMR_untreated','IMR_E2','dIMR_pct','Accepted','Residual_per_h'};
rows = {};
for src = fm
    Ps = qsp.params(S.ids{src});
    de = Ps.eNOS_activity*(d4.m.eNOS_activity - 1); dv = Ps.vasc_estrogen*(d4.m.vasc_estrogen - 1);
    for s = fm
        P0 = qsp.params(S.ids{s});
        P = P0; f = fieldnames(dm);
        for i = 1:numel(f), P.(f{i}) = P.(f{i}) * dm.(f{i}); end
        P.eNOS_activity = P.eNOS_activity + de; P.vasc_estrogen = P.vasc_estrogen + dv;
        P = qsp.bound_state(P);
        [y, info] = qsp.steady(P, Yss(:,s));
        if ~info.ok, error('qsp:equalinc', 'Equal-increment run rejected (%s)', S.labels{s}); end
        o = qsp.outputs(y); v = R(1,s).o;
        rows(end+1,:) = {S.labels{src}, S.labels{s}, de, dv, v.CFR, o.CFR, 100*(o.CFR/v.CFR-1), ...
            v.IMR, o.IMR, 100*(o.IMR/v.IMR-1), info.ok, info.residual}; %#ok<SAGROW>
        fprintf('  Equal increments of %s (+%.3f eNOS, +%.3f vasc. estrogen) in %-11s: CFR %.3f (%+.1f%%), IMR %.1f U (%+.1f%%)\n', ...
            S.labels{src}, de, dv, S.labels{s}, o.CFR, 100*(o.CFR/v.CFR-1), o.IMR, 100*(o.IMR/v.IMR-1));
    end
end
qsp.write_csv(fullfile(outdir,'Interventions_EqualIncrement.csv'), hdr, rows);

%% Figure 1 -- time course after starting the estradiol (E2) scenario from the untreated steady state
[opts, solver] = qsp.solver_opts();
tgrid = (0:2:600)';
fs = [4 6];   % F-Post-T2DM, M-T2DM
TCm = cell(1,2);
for k = 1:2
    P0 = qsp.params(S.ids{fs(k)});
    Pm = qsp.apply_drug(P0, D(4));
    [~, TCm{k}] = solver(@(t,y) qsp.rhs(t,y,Pm), tgrid, Yss(:,fs(k)), opts);
end
save(fullfile(outdir,'Interventions_E2_TimeCourse.mat'), 'tgrid', 'TCm', 'Yss');
h = qsp.fig(6.2);
P1 = {[0.10 0.62 0.37 0.27], [0.59 0.62 0.37 0.27], [0.10 0.22 0.37 0.27], [0.59 0.22 0.37 0.27]};
spec = {17,'CFR (model)',[2.5 2.0 1.5],{'--',':','-.'}; 18,'IMR (model U)',[25 40],{'--','-.'};
        13,'E/e'' (model units)',[14 15],{':','--'}; 14,'NO (\muM)',[],{}};
for p = 1:4
    ax = subplot(2,2,p); hold(ax,'on');
    hl = [];
    for k = 1:2
        c = S.colors(fs(k),:);
        hl(end+1) = plot(ax, tgrid, TCm{k}(:,spec{p,1}), '-', 'Color', c, 'LineWidth', 1.75);
        hl(end+1) = plot(ax, tgrid([1 end]), Yss(spec{p,1},fs(k))*[1 1], ':', 'Color', c, 'LineWidth', 1.25);
    end
    set(ax,'XLim',[0 tgrid(end)]); yl = get(ax,'YLim');
    th = spec{p,3}; if ~isempty(th), yl(2) = max(yl(2), 1.08*max(th)); end
    set(ax,'YLim',[0 yl(2)]); for j = 1:numel(th), qsp.hline(ax, th(j), spec{p,4}{j}); end
    xlabel(ax,'Model time after start (h)'); ylabel(ax, spec{p,2});
    qsp.pos(ax, P1{p}); qsp.letter(ax, char('A'+p-1));
    if p == 1
        qsp.bottom_legend(ax, hl, {'F-Post-T2DM + estradiol','F-Post-T2DM untreated', ...
            'M-T2DM + estradiol*','M-T2DM untreated'}, 2, [0.005 0.08]);
    end
end
qsp.save_fig(h, figdir, 'Figure_1_Estradiol_TimeCourse');

%% Figure 2 -- CFR and IMR by arm in the three diabetic states
ds = [2 4 6];
h = qsp.fig(6.0);
for p = 1:2
    ax = subplot(2,1,p); hold(ax,'on');
    M = zeros(nA, 3);
    for a = 1:nA, for k = 1:3
        if p == 1, M(a,k) = R(a,ds(k)).o.CFR; else, M(a,k) = R(a,ds(k)).o.IMR; end
    end, end
    hb = bar(ax, M, 0.85);
    for k = 1:3, set(hb(k), 'FaceColor', S.colors(ds(k),:), 'EdgeColor', [0 0 0], 'LineWidth', 0.5); end
    set(ax, 'XTick', 1:nA, 'XTickLabel', {D.abbrev}, 'XLim', [0.4 nA+0.6]);
    if p == 1
        ylabel(ax,'CFR (model)'); set(ax,'YLim',[0 3.6]);
        qsp.hline(ax,2.5,'--'); qsp.hline(ax,2.0,':'); qsp.hline(ax,1.5,'-.');
        legend(ax, hb, S.labels(ds), 'Location','northwest','Box','off','FontSize',9);
    else
        ylabel(ax,'IMR (model U)'); yl = get(ax,'YLim'); set(ax,'YLim',[0 yl(2)]);
        qsp.hline(ax,25,'--'); qsp.hline(ax,40,'-.');
    end
    qsp.letter(ax, char('A'+p-1));
end
qsp.save_fig(h, figdir, 'Figure_2_Interventions_CFR_IMR');

%% Figure 3 -- relative response (% change vs untreated) in the three diabetic states
h = qsp.fig(6.0);
for p = 1:2
    ax = subplot(2,1,p); hold(ax,'on');
    M = zeros(nA-1, 3); A = zeros(nA-1, 3);
    for a = 2:nA, for k = 1:3
        v = R(1,ds(k)).o; o = R(a,ds(k)).o;
        if p == 1
            M(a-1,k) = 100*(o.CFR/v.CFR - 1); A(a-1,k) = o.CFR - v.CFR;
        else
            M(a-1,k) = 100*(o.IMR/v.IMR - 1); A(a-1,k) = o.IMR - v.IMR;
        end
    end, end
    hb = bar(ax, M, 0.85);
    for k = 1:3, set(hb(k), 'FaceColor', S.colors(ds(k),:), 'EdgeColor', [0 0 0], 'LineWidth', 0.5); end
    set(ax, 'XTick', 1:nA-1, 'XTickLabel', {D(2:end).abbrev}, 'XLim', [0.4 nA-0.4]);
    line(ax, get(ax,'XLim'), [0 0], 'Color', [0 0 0], 'LineWidth', 0.75, 'HandleVisibility','off');
    % Absolute change printed on each bar alongside the percentage scale.
    % Room for the labels is added only on the side(s) where bars end.
    yl = get(ax,'YLim'); pad = 0.26*(yl(2)-yl(1));
    set(ax,'YLim',[yl(1)-pad*any(M(:) < 0), yl(2)+pad*any(M(:) > 0)]);
    yl = get(ax,'YLim'); gap = 0.012*(yl(2)-yl(1));
    if p == 1, fmt = '%+.2f'; else, fmt = '%+.1f'; end
    for k = 1:3
        % Exact bar centers from MATLAB (XEndPoints); fixed offsets elsewhere.
        if isprop(hb(k), 'XEndPoints'), xc = get(hb(k), 'XEndPoints');
        else, xc = (1:(nA-1)) + (k - 2)*(0.85/3); end
        for g = 1:(nA-1)
            if M(g,k) >= 0, ha = 'left'; yk = M(g,k) + gap; else, ha = 'right'; yk = M(g,k) - gap; end
            text(ax, xc(g), yk, sprintf(fmt, A(g,k)), 'Rotation', 90, ...
                 'HorizontalAlignment', ha, 'VerticalAlignment', 'middle', ...
                 'FontSize', 6.5, 'Clipping', 'on');
        end
    end
    if p == 1, ylabel(ax,'CFR change vs untreated (%)');
        legend(ax, hb, S.labels(ds), 'Location','northwest','Box','off','FontSize',9);
    else, ylabel(ax,'IMR change vs untreated (%)'); end
    qsp.letter(ax, char('A'+p-1));
end
qsp.save_fig(h, figdir, 'Figure_3_Interventions_Relative_Response');

%% Figure S3 -- heatmaps of CFR and IMR (rows = arms, columns = states)
h = qsp.fig(5.2);
PA = {[0.13 0.25 0.26 0.63], [0.60 0.25 0.26 0.63]}; PC = {[0.405 0.25 0.015 0.63], [0.875 0.25 0.015 0.63]};
for p = 1:2
    ax = subplot(1,2,p);
    M = zeros(nA, S.n);
    for a = 1:nA, for s = 1:S.n
        if p == 1, M(a,s) = R(a,s).o.CFR; else, M(a,s) = R(a,s).o.IMR; end
    end, end
    imagesc(ax, M); colormap(ax, qsp.cmap(256)); cb = colorbar(ax);
    if p == 1, ylabel(cb,'CFR (model)'); fmt = '%.2f'; else, ylabel(cb,'IMR (model U)'); fmt = '%.0f'; end
    cl = get(ax,'CLim');
    for a = 1:nA, for s = 1:S.n
        tc = [1 1 1]; if (M(a,s)-cl(1))/(cl(2)-cl(1)) > 0.6, tc = [0 0 0]; end
        text(ax, s, a, sprintf(fmt, M(a,s)), 'HorizontalAlignment','center', 'Color', tc, 'FontSize', 8);
    end, end
    set(ax,'XTick',1:S.n,'XTickLabel',S.labels,'YTick',1:nA,'YTickLabel',{D.abbrev},'TickLength',[0 0]);
    if exist('OCTAVE_VERSION','builtin') == 0, set(ax,'XTickLabelRotation',45); end
    if p == 2, set(ax,'YTickLabel',{}); end   % arm names shown once, on panel A
    qsp.pos(ax, PA{p}); qsp.pos(cb, PC{p}); qsp.letter(ax, char('A'+p-1));
end
qsp.save_fig(h, figdir, 'Figure_S3_Interventions_Heatmap');

%% Figure S4 -- responder matrix (diabetic states x active arms)
h = qsp.fig(3.6);
PA = {[0.17 0.27 0.33 0.55], [0.60 0.27 0.33 0.55]};
ttl = {'CFR \geq 2.5','IMR \leq 25 U'};
for p = 1:2
    ax = subplot(1,2,p);
    M = zeros(3, nA-1);
    for k = 1:3, for a = 2:nA
        o = R(a,ds(k)).o;
        if p == 1, M(k,a-1) = o.CFR >= 2.5; else, M(k,a-1) = o.IMR <= 25; end
    end, end
    imagesc(ax, M, [0 1]); colormap(ax, [1 1 1; 0.55 0.55 0.55]);
    for k = 1:3, for a = 1:nA-1
        if M(k,a), lab = 'Yes'; else, lab = 'No'; end
        text(ax, a, k, lab, 'HorizontalAlignment','center', 'FontSize', 9);
    end, end
    set(ax,'XTick',1:nA-1,'XTickLabel',{D(2:end).abbrev},'YTick',1:3,'YTickLabel',S.labels(ds),'TickLength',[0 0]);
    if exist('OCTAVE_VERSION','builtin') == 0, set(ax,'XTickLabelRotation',45); end
    if p == 2, set(ax,'YTickLabel',{}); end   % state names shown once, on panel A
    title(ax, ttl{p}, 'FontWeight','normal'); qsp.pos(ax, PA{p}); qsp.letter(ax, char('A'+p-1));
end
qsp.save_fig(h, figdir, 'Figure_S4_Responder_Matrix');
fprintf('Script2_Interventions done.\n');

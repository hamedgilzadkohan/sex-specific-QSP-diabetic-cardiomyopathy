%% Script3_Sensitivity.m  --  Local and global sensitivity analysis (model v2.0)
%  Local: one-at-a-time +20% and -20% perturbation of all 75 parameters
%         (64 shared + 11 state-specific) in F-Post-T2DM, M-T2DM and F-Pre-H,
%         each perturbed around THAT state's own nominal values (v1.1 bug fixed).
%         SI_up = (dy/y0)/0.2, SI_down = (dy/y0)/(-0.2), SI_central = (y+ - y-)/(0.4*y0).
%  Global: Morris elementary-effects screening in F-Post-T2DM, 75 factors,
%         r = 20 trajectories, 4 levels, multiplier range 0.5-2x (log scale), seed 42.
%  Every run starts from the state's untreated steady state and is integrated to
%  convergence (qsp.steady); runs failing any qsp.steady check are recorded as NaN.
%  Bounded fractions (eNOS_activity, vasc_estrogen, estrogen_prot) are capped at
%  1.0 after perturbation (qsp.bound_state).
%  Produces: Sensitivity_Local.csv, Sensitivity_Morris.csv, Figure_S9, Figure_S10, Figure_S12
if ~exist('outdir','var'), outdir = fullfile(pwd,'results'); end
if ~exist(outdir,'dir'), mkdir(outdir); end
if ~exist('quick','var'), quick = false; end   % quick = true only for code testing
figdir = fullfile(outdir,'figures');
S = qsp.states();
fprintf('\n== Script3_Sensitivity ==\n');
names = qsp.param_names('all');  nP = numel(names);
out = {'CFR','IMR','Ee','PGC1a','Cer'};  nO = numel(out);
focus = [4 6 1];                         % F-Post-T2DM, M-T2DM, F-Pre-H
if quick, names = names([1:3 53 55 63 65:67]); nP = numel(names); end

%% Local OAT
SIu = nan(nP,nO,3); SId = SIu; SIc = SIu; nfail = 0;
for f = 1:3
    P0 = qsp.params(S.ids{focus(f)});
    [y0, info0] = qsp.steady(P0);  o0 = qsp.outputs(y0);
    if ~info0.ok, error('qsp:initial', '%s untreated steady state rejected', S.labels{focus(f)}); end
    base = cellfun(@(k) o0.(k), out);
    for i = 1:nP
        yy = nan(2,nO);
        for d = 1:2
            P = P0; sgn = 3 - 2*d;                    % +1 then -1
            P.(names{i}) = P0.(names{i})*(1 + 0.2*sgn);
            P = qsp.bound_state(P);   % bounded fractions stay <= 1.0
            [y, info] = qsp.steady(P, y0);
            if info.ok
                o = qsp.outputs(y); yy(d,:) = cellfun(@(k) o.(k), out);
            else
                nfail = nfail + 1;
            end
        end
        SIu(i,:,f) = ((yy(1,:) - base)./base)/0.2;
        SId(i,:,f) = ((yy(2,:) - base)./base)/(-0.2);
        SIc(i,:,f) = (yy(1,:) - yy(2,:))./(0.4*base);
    end
    fprintf('  OAT %s done\n', S.labels{focus(f)});
end
fprintf('  OAT failed or non-converged runs: %d\n', nfail);
hdr = {'State','Parameter','Output','SI_up_plus20','SI_down_minus20','SI_central'};
rows = {};
for f = 1:3, for i = 1:nP, for k = 1:nO
    rows(end+1,:) = {S.labels{focus(f)}, names{i}, out{k}, SIu(i,k,f), SId(i,k,f), SIc(i,k,f)}; %#ok<SAGROW>
end, end, end
qsp.write_csv(fullfile(outdir,'Sensitivity_Local.csv'), hdr, rows);

%% Morris screening (F-Post-T2DM)
rng(42, 'twister');
r = 20; if quick, r = 2; end
lev = 4; Delta = lev/(2*(lev-1));            % 2/3
P0 = qsp.params(S.ids{4}); [y0, info0] = qsp.steady(P0); o0 = qsp.outputs(y0);
if ~info0.ok, error('qsp:initial', 'F-Post-T2DM untreated steady state rejected (Morris)'); end
mout = {'CFR','IMR'}; base = [o0.CFR o0.IMR];
EE = nan(r, nP, 2); mfail = 0;
grid = (0:lev-1)/(lev-1);
for t = 1:r
    x = grid(randi(lev, 1, nP));
    order = randperm(nP);
    [yprev, okprev] = qsp.morris_eval(P0, names, x, y0, mout);
    for j = 1:nP
        i = order(j);
        if x(i) + Delta <= 1, step = Delta; else, step = -Delta; end
        x(i) = x(i) + step;
        [ynew, ok] = qsp.morris_eval(P0, names, x, y0, mout);
        if ok && okprev, EE(t,i,:) = reshape(((ynew - yprev)./base)/step, 1, 1, 2);
        else, mfail = mfail + 1; end
        yprev = ynew; okprev = ok;
    end
end
fprintf('  Morris failed or non-converged steps: %d\n', mfail);
mu_star = nan(nP,2); sigma = nan(nP,2);
for i = 1:nP, for k = 1:2
    e = EE(:,i,k); e = e(isfinite(e));
    if ~isempty(e), mu_star(i,k) = mean(abs(e)); sigma(i,k) = std(e); end
end, end
hdr = {'Parameter','mu_star_CFR','sigma_CFR','mu_star_IMR','sigma_IMR'};
rows = cell(nP,5);
for i = 1:nP, rows(i,:) = {names{i}, mu_star(i,1), sigma(i,1), mu_star(i,2), sigma(i,2)}; end
qsp.write_csv(fullfile(outdir,'Sensitivity_Morris.csv'), hdr, rows);
save(fullfile(outdir,'Sensitivity.mat'), 'names','out','SIu','SId','SIc','EE','mu_star','sigma','nfail','mfail');

%% Top drivers printed (F-Post-T2DM, central SI)
for k = 1:2
    [~, ix] = sort(abs(SIc(:,k,1)), 'descend');
    fprintf('  Top %s drivers (F-Post-T2DM, central SI):\n', out{k});
    for j = 1:min(8,nP)
        fprintf('    %-15s %+.3f  (+20%%: %+.3f, -20%%: %+.3f)\n', names{ix(j)}, ...
            SIc(ix(j),k,1), SIu(ix(j),k,1), SId(ix(j),k,1));
    end
end

%% Figure S9 -- tornado, top 10 by |central SI| (F-Post-T2DM), +20% and -20% shown
h = qsp.fig(4.8);
for k = 1:2
    ax = subplot(1,2,k); hold(ax,'on');
    [~, ix] = sort(abs(SIc(:,k,1)), 'descend'); ix = ix(1:min(10,nP)); ix = flipud(ix(:));
    hb = barh(ax, [SIu(ix,k,1) SId(ix,k,1)], 0.8);
    set(hb(1),'FaceColor',[0 114 178]/255,'EdgeColor','none');
    set(hb(2),'FaceColor',[230 159 0]/255,'EdgeColor','none');
    set(ax,'YTick',1:numel(ix),'YTickLabel',names(ix),'YLim',[0.4 numel(ix)+0.6]);
    try, set(ax,'TickLabelInterpreter','none'); catch, end
    line(ax,[0 0],[0.4 numel(ix)+0.6],'Color',[0 0 0],'LineWidth',0.75,'HandleVisibility','off');
    xlabel(ax, ['Sensitivity index, ' out{k}]);
    if k == 1, legend(ax, hb, {'+20%','-20%'}, 'Location','southwest','Box','off','FontSize',9); end
    qsp.letter(ax, char('A'+k-1));
end
qsp.save_fig(h, figdir, 'Figure_S9_Sensitivity_Tornado');

%% Figure S10 -- central SI for all parameters x 5 outputs (F-Post-T2DM)
h = qsp.fig(9.5);
half = ceil(nP/2); parts = {1:half, half+1:nP};
v = abs(SIc(:,:,1)); lim = max(v(isfinite(v))); if isempty(lim) || lim == 0, lim = 1; end
div = [linspace(0,1,128)' linspace(0.447,1,128)' linspace(0.698,1,128)'; ...
       ones(128,1) linspace(1,0.624,128)' linspace(1,0,128)'];   % blue-white-orange
for k = 1:2
    ax = subplot(1,2,k); idx = parts{k};
    if isempty(idx), axis(ax,'off'); continue; end
    imagesc(ax, SIc(idx,:,1), [-lim lim]); colormap(ax, div);
    set(ax,'YTick',1:numel(idx),'YTickLabel',names(idx),'XTick',1:nO, ...
        'XTickLabel',{'CFR','IMR','E/e''','PGC-1a','Cer'},'TickLength',[0 0],'FontSize',9);
    try, set(ax,'TickLabelInterpreter','none'); catch, end
    if k == 2, cb = colorbar(ax); ylabel(cb, 'Central sensitivity index'); qsp.pos(cb, [0.875 0.07 0.018 0.84]); end
    PA = {[0.17 0.07 0.25 0.84], [0.60 0.07 0.25 0.84]}; qsp.pos(ax, PA{k});
    qsp.letter(ax, char('A'+k-1));
end
qsp.save_fig(h, figdir, 'Figure_S10_Sensitivity_Heatmap');

%% Figure S12 -- Morris mu* vs sigma
h = qsp.fig(3.8);
for k = 1:2
    ax = subplot(1,2,k); hold(ax,'on');
    plot(ax, mu_star(:,k), sigma(:,k), 'o', 'MarkerSize', 4, 'MarkerFaceColor', [0 114 178]/255, ...
         'MarkerEdgeColor', 'none');
    [~, ix] = sort(mu_star(:,k), 'descend');
    top = ix(1:min(6,nP));
    xlabel(ax, ['\mu^* (' mout{k} ')']); ylabel(ax, ['\sigma (' mout{k} ')']);
    xl = [0, 1.45*max(mu_star(:,k))]; yl = [0, 1.15*max(sigma(:,k))];
    set(ax, 'XLim', xl, 'YLim', yl);
    % label the six largest mu*; stack labels vertically so they do not overlap
    [ys, o] = sort(sigma(top,k)); top = top(o);
    dy = 0.075*diff(yl); ylab = ys;
    for j = 2:numel(ylab), ylab(j) = max(ylab(j), ylab(j-1) + dy); end
    if ylab(end) > yl(2), ylab = ylab - (ylab(end) - 0.97*yl(2)); end
    xlab = mu_star(top,k) + 0.04*diff(xl);
    for j = 1:numel(top)
        if abs(ylab(j) - ys(j)) > 1e-12
            plot(ax, [mu_star(top(j),k) xlab(j)], [ys(j) ylab(j)], '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
        end
        text(ax, xlab(j), ylab(j), names{top(j)}, 'FontSize', 8, 'Interpreter', 'none', ...
             'VerticalAlignment', 'middle');
    end
    qsp.letter(ax, char('A'+k-1));
end
qsp.save_fig(h, figdir, 'Figure_S12_Morris_Screening');
fprintf('Script3_Sensitivity done.\n');

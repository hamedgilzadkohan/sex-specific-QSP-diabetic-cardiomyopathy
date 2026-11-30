%% Script5_ParameterSwap.m  --  Parameter-block swap between F-Post-T2DM and M-T2DM (model v2.0)
%  Asks how much of the modeled F-Post-T2DM vs M-T2DM difference comes from the
%  estrogen-related parameters and how much from the diabetes-related parameters,
%  UNDER THE ASSUMED PARAMETERIZATION (a conditional model decomposition, not an
%  estimate of a biological contribution). All shared rate constants are identical.
%
%  Two-block 2 x 2 factorials (symmetric/Shapley split: each block's share is its
%  average effect over both orders of swapping):
%    Variant A  Estrogen block : E2_ss, k_ERb_sens, estrogen_prot, eNOS_activity, vasc_estrogen
%               Diabetes block : T2DM_factor, mito_stress, ROS_drive, T2DM_ins_res, FA_overflow, ET1_basal_mult
%    Variant B  as A, but mito_stress and ROS_drive (also raised in F-Post-H) move to the estrogen block
%    Variant C  as A, but every stressor also raised in F-Post-H (mito_stress, ROS_drive,
%               T2DM_ins_res, FA_overflow, ET1_basal_mult) moves to the estrogen/menopause block,
%               leaving only T2DM_factor in the diabetes block
%  Five-group Shapley decomposition (all 32 combinations), splitting the estrogen block:
%    vascular scalars (eNOS_activity, vasc_estrogen); receptor axis (E2_ss, k_ERb_sens);
%    estrogen protection (estrogen_prot); menopause-shared stressors (mito_stress, ROS_drive,
%    T2DM_ins_res, FA_overflow, ET1_basal_mult); diabetes amplifier (T2DM_factor).
%  Untreated steady states plus the E2 and S+E2 arms are reported for each 2 x 2 cell.
%  Every run must pass all qsp.steady checks; otherwise the script stops with an error.
%  Produces: Swap_Results.csv, Swap_Decomposition.csv, Swap_Shapley5.csv
if ~exist('outdir','var'), outdir = fullfile(pwd,'results'); end
if ~exist(outdir,'dir'), mkdir(outdir); end
fprintf('\n== Script5_ParameterSwap ==\n');
PF = qsp.params('female_post_T2DM'); PM = qsp.params('male_T2DM'); D = qsp.drugs();
estA = {'E2_ss','k_ERb_sens','estrogen_prot','eNOS_activity','vasc_estrogen'};
variants = struct('name', {'A','B','C'}, ...
    'est', {estA, [estA {'mito_stress','ROS_drive'}], ...
            [estA {'mito_stress','ROS_drive','T2DM_ins_res','FA_overflow','ET1_basal_mult'}]}, ...
    'dia', {{'T2DM_factor','mito_stress','ROS_drive','T2DM_ins_res','FA_overflow','ET1_basal_mult'}, ...
            {'T2DM_factor','T2DM_ins_res','FA_overflow','ET1_basal_mult'}, ...
            {'T2DM_factor'}});
srcname = {'F-Post-T2DM','M-T2DM'}; src = {PF, PM};
hdr = {'Variant','Estrogen_block_from','Diabetes_block_from','Arm','CFR','IMR_U','Ee','Class', ...
       'dCFR_pct_vs_untreated','dIMR_pct_vs_untreated','Accepted','Residual_per_h'};
rows = {}; dec = {};
arms = [1 4 6];   % Vehicle, E2, S+E2
lab = {'CFR','IMR'};
for v = 1:numel(variants)
    Y = zeros(2,2,3,3);   % est source, dia source, arm, [CFR IMR Ee]
    for e = 1:2, for g = 1:2
        P = PF;   % shared constants identical in both states
        for i = 1:numel(variants(v).est), n = variants(v).est{i}; P.(n) = src{e}.(n); end
        for i = 1:numel(variants(v).dia), n = variants(v).dia{i}; P.(n) = src{g}.(n); end
        [y0, info0] = qsp.steady(P);
        if ~info0.ok, error('qsp:swap', 'Swap run rejected (variant %s, untreated)', variants(v).name); end
        for a = 1:3
            [y, info] = qsp.steady(qsp.apply_drug(P, D(arms(a))), y0);
            if ~info.ok, error('qsp:swap', 'Swap run rejected (variant %s, %s)', variants(v).name, D(arms(a)).abbrev); end
            o = qsp.outputs(y); Y(e,g,a,:) = [o.CFR o.IMR o.Ee];
            rows(end+1,:) = {variants(v).name, srcname{e}, srcname{g}, D(arms(a)).abbrev, o.CFR, o.IMR, o.Ee, o.Class, ...
                100*(o.CFR/Y(e,g,1,1)-1), 100*(o.IMR/Y(e,g,1,2)-1), info.ok, info.residual}; %#ok<SAGROW>
        end
    end, end
    for k = 1:2   % CFR, IMR (untreated)
        y = squeeze(Y(:,:,1,k));     % y(e,g); index 1 = F-Post-T2DM source, 2 = M-T2DM source
        gap = y(1,1) - y(2,2);
        est = 0.5*((y(1,1)-y(2,1)) + (y(1,2)-y(2,2)));
        dia = 0.5*((y(1,1)-y(1,2)) + (y(2,1)-y(2,2)));
        dec(end+1,:) = {variants(v).name, lab{k}, y(1,1), y(2,2), gap, est, dia, 100*est/gap, 100*dia/gap}; %#ok<SAGROW>
        fprintf('  Variant %s %s: gap %.3f; estrogen block %.3f (%.1f%%), diabetes block %.3f (%.1f%%)\n', ...
            variants(v).name, lab{k}, gap, est, 100*est/gap, dia, 100*dia/gap);
    end
end
qsp.write_csv(fullfile(outdir,'Swap_Results.csv'), hdr, rows);
qsp.write_csv(fullfile(outdir,'Swap_Decomposition.csv'), ...
    {'Variant','Output','F_Post_T2DM','M_T2DM','Gap','Estrogen_block','Diabetes_block','Estrogen_pct','Diabetes_pct'}, dec);

%% Five-group Shapley decomposition (untreated CFR and IMR)
groups = {{'eNOS_activity','vasc_estrogen'}, {'E2_ss','k_ERb_sens'}, {'estrogen_prot'}, ...
          {'mito_stress','ROS_drive','T2DM_ins_res','FA_overflow','ET1_basal_mult'}, {'T2DM_factor'}};
gname = {'Vascular scalars (eNOS_activity, vasc_estrogen)', 'Receptor axis (E2_ss, k_ERb_sens)', ...
         'Estrogen protection (estrogen_prot)', 'Menopause-shared stressors', 'Diabetes amplifier (T2DM_factor)'};
nG = numel(groups); V = nan(2^nG, 2);
for m = 0:2^nG-1
    P = PM;                              % start from M-T2DM values
    for g = 1:nG
        if bitand(m, 2^(g-1))            % group g takes F-Post-T2DM values
            for i = 1:numel(groups{g}), n = groups{g}{i}; P.(n) = PF.(n); end
        end
    end
    [y, info] = qsp.steady(P);
    if ~info.ok, error('qsp:swap', 'Shapley run rejected (mask %d)', m); end
    o = qsp.outputs(y); V(m+1,:) = [o.CFR o.IMR];
end
phi = zeros(nG, 2);
for g = 1:nG
    for m = 0:2^nG-1
        if bitand(m, 2^(g-1)), continue; end
        k = sum(bitget(m, 1:nG));
        w = factorial(k)*factorial(nG-k-1)/factorial(nG);
        phi(g,:) = phi(g,:) + w*(V(m+1+2^(g-1),:) - V(m+1,:));
    end
end
gap = V(end,:) - V(1,:);                 % F-Post-T2DM minus M-T2DM
shp = cell(nG, 6);
for g = 1:nG
    shp(g,:) = {gname{g}, strjoin(groups{g}, ' '), phi(g,1), 100*phi(g,1)/gap(1), phi(g,2), 100*phi(g,2)/gap(2)};
    fprintf('  Shapley %-48s CFR %5.1f%%  IMR %5.1f%%\n', gname{g}, 100*phi(g,1)/gap(1), 100*phi(g,2)/gap(2));
end
qsp.write_csv(fullfile(outdir,'Swap_Shapley5.csv'), ...
    {'Group','Parameters','CFR_contribution','CFR_pct','IMR_contribution','IMR_pct'}, shp);
fprintf('Script5_ParameterSwap done.\n');

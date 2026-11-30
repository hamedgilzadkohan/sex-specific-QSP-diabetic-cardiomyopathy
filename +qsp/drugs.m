function D = drugs()
%QSP.DRUGS  Intervention scenarios (Supplement Table S3).
%   Each scenario multiplies named parameters by fixed, dimensionless,
%   assumed factors. eNOS effects are applied once through eNOS_activity,
%   which is capped at 1.0 after all multipliers (qsp.apply_drug).
%   v2.0 change: the estradiol (E2) scenario raises eNOS_activity once (x1.50);
%   v1.1 applied an additional x1.50 'eNOS boost' (effective x2.25 before the cap).
%   The bounded parameters eNOS_activity, vasc_estrogen and estrogen_prot are
%   capped at 1.0 after all multipliers (qsp.bound_state).
%   The E2 scenario (E2_ss x8) is an estrogen-pathway counterfactual, not a
%   clinical therapy, in F-Pre-T2DM and in the male states; final E2 differs
%   by state (40 pM in F-Post-T2DM, 240 pM in males, 1,200 pM in F-Pre-T2DM),
%   so responses are not matched-exposure comparisons.
D(1).name = 'Vehicle';        D(1).abbrev = 'Vehicle'; D(1).m = struct();
D(2).name = 'Empagliflozin';  D(2).abbrev = 'SGLT2i';
D(2).m = struct('k_ROS_prod',0.75,'k_Psi_form',1.20,'T2DM_factor',0.85, ...
                'T2DM_ins_res',0.80,'FA_overflow',0.85,'k_Cer_ROS',0.80, ...
                'k_NO_ROS_scav',0.80,'eNOS_activity',1.10);
D(3).name = 'Semaglutide';    D(3).abbrev = 'GLP-1 RA';
D(3).m = struct('T2DM_factor',0.80,'ROS_drive',0.85, ...
                'T2DM_ins_res',0.65,'FA_overflow',0.70,'k_Cer_FA',0.75, ...
                'k_ET1_cer',0.85,'eNOS_activity',1.05);
D(4).name = 'Estradiol scenario'; D(4).abbrev = 'E2';
D(4).m = struct('E2_ss',8.0,'k_ERb_sens',1.25,'mito_stress',0.85, ...
                'estrogen_prot',1.40,'k_Cer_FA',0.80, ...
                'eNOS_activity',1.50,'vasc_estrogen',1.60,'ET1_basal_mult',0.70);
D(5).name = 'Sacubitril/valsartan'; D(5).abbrev = 'ARNI';
D(5).m = struct('T2DM_factor',0.92,'k_Col_ROS',0.75,'k_Col_cer',0.75, ...
                'k_Ee_Col',0.80,'k_MRes_colx',0.70,'k_WS_Ee',0.75, ...
                'eNOS_activity',1.08);
D(6).name = 'SGLT2i + estradiol'; D(6).abbrev = 'S+E2';   D(6).m = combine(D(2).m, D(4).m);
D(7).name = 'SGLT2i + GLP-1 RA'; D(7).abbrev = 'S+G'; D(7).m = combine(D(2).m, D(3).m);
end

function m = combine(a, b)
% Combination arms multiply the factors of their components.
m = a; f = fieldnames(b);
for i = 1:numel(f)
    if isfield(m, f{i}), m.(f{i}) = m.(f{i}) * b.(f{i});
    else, m.(f{i}) = b.(f{i}); end
end
end

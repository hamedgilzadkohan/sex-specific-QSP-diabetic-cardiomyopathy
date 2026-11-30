function P = params(state)
%QSP.PARAMS  Full parameter set and initial conditions for one sex-disease state.
%   P = qsp.params('female_post_T2DM') returns a flat struct with every
%   model parameter and P.y0, the 19 initial conditions (Table S1C).
%
%   Values are identical to model v1.1. Changes in v2.0:
%     - k_E2 (h^-1, estradiol relaxation, Eq 1) is now separate from
%       k_ERb_on (pM^-1 h^-1, receptor activation, Eq 2); both remain 0.05.
%     - The CFR ceiling (CFR_max = 3.5) and the membrane-potential reference
%       (dPsi_ref = 50, used in Layers 2 and 3) are explicit parameters.
%     - Unused constants Cer_ref and Col_ref were removed.
%   All values are assumed (calibrated to literature ranges), not measured.

% ---------------- Layer 1 shared rate constants ----------------
P.k_E2 = 0.05;  P.k_ERb_on = 0.05; P.k_ERb_off = 0.10;
P.k_PGC_basal = 0.08; P.k_PGC_ERb = 0.25; P.k_PGC_deg = 0.15;
P.k_Mito_form = 0.12; P.k_Mito_deg = 0.05;
P.k_ROS_prod = 0.20; P.k_ROS_mito = 0.15; P.k_ROS_scav = 0.30;
P.k_MnSOD_basal = 2.00; P.k_MnSOD_ROS = 8.00; P.k_MnSOD_PGC = 5.00; P.k_MnSOD_deg = 0.05;
P.k_Psi_form = 3.00; P.k_Psi_ROS = 1.50; P.k_Psi_deg = 0.08;
% ---------------- Layer 2 shared rate constants ----------------
P.k_AMPK_basal = 0.10; P.k_AMPK_dPsi = 0.08; P.k_AMPK_ROS = 0.06; P.k_AMPK_deg = 0.12;
P.dPsi_ref = 50.0;
P.k_FAO_AMPK = 0.20; P.k_FAO_PGC = 0.15; P.k_FAO_deg = 0.10; P.k_FAO_cer_inh = 0.05;
P.k_Gluc_basal = 0.12; P.k_Gluc_ins_res = 0.08; P.k_Gluc_deg = 0.10;
P.k_Cer_FA = 0.08; P.k_Cer_ROS = 0.10; P.k_Cer_deg = 0.04;
P.k_Col_ROS = 0.06; P.k_Col_cer = 0.04; P.k_Col_deg = 0.02;
P.k_Ee_Col = 0.10; P.k_Ee_Cer = 0.06; P.k_Ee_dPsi = 0.04; P.k_Ee_deg = 0.03;
% ---------------- Layer 3 shared rate constants ----------------
P.k_NO_basal = 0.50; P.k_NO_cer_inh = 0.08; P.k_NO_ROS_scav = 0.20; P.k_NO_deg = 0.15;
P.k_ET1_basal = 0.05; P.k_ET1_ROS = 0.12; P.k_ET1_cer = 0.08; P.k_ET1_NO_inh = 0.10; P.k_ET1_deg = 0.08;
P.k_MRes_ET1 = 0.15; P.k_MRes_colx = 0.10; P.k_MRes_NO_dil = 0.20; P.k_MRes_deg = 0.05;
P.k_CFR_MRes = 0.20; P.k_CFR_dPsi = 0.10; P.k_CFR_deg = 0.30; P.CFR_max = 3.5;
P.k_IMR_MRes = 0.12; P.k_IMR_Ee = 0.04; P.k_IMR_deg = 0.03;
P.k_WS_Ee = 0.04; P.k_WS_IMR = 0.002; P.k_WS_colx = 0.06; P.k_WS_deg = 0.03;

% ---------------- State-specific parameters (Table S1B) and ICs (Table S1C) ----
%  columns: E2_ss k_ERb_sens T2DM_factor mito_stress ROS_drive T2DM_ins_res
%           FA_overflow estrogen_prot eNOS_activity vasc_estrogen ET1_basal_mult
switch state
    case 'female_pre_healthy'
        v  = [150 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00];
        y0 = [150 0.20 0.50 30 1.00 60 1.00,  1.00 1.0 1.00 4.0 1.0 7.0,  0.80 1.00 1.00 3.20 15.0 1.00];
    case 'female_pre_T2DM'
        v  = [150 0.65 1.60 1.40 1.80 2.20 1.80 0.65 0.65 0.65 1.50];
        y0 = [150 0.15 0.40 25 1.50 70 0.80,  0.90 1.2 0.70 7.0 1.2 10.0, 0.55 1.40 1.30 2.40 28.0 1.30];
    case 'female_post_healthy'
        v  = [ 15 0.80 1.00 1.20 1.20 1.30 1.30 0.70 0.75 0.70 1.20];
        y0 = [ 15 0.15 0.40 25 1.20 65 0.90,  0.95 1.0 0.90 5.5 1.1 9.0,  0.65 1.15 1.15 2.80 20.0 1.10];
    case 'female_post_T2DM'
        v  = [  5 0.50 1.80 1.70 2.20 2.60 2.20 0.35 0.35 0.30 2.00];
        y0 = [  5 0.10 0.35 20 1.80 75 0.70,  0.70 1.5 0.50 10.0 1.5 13.0, 0.30 1.80 1.70 1.80 42.0 1.70];
    case 'male_healthy'
        v  = [ 30 0.60 1.00 1.00 1.10 1.10 1.10 0.60 0.80 0.60 1.05];
        y0 = [ 30 0.12 0.45 28 1.10 55 0.95,  1.00 1.0 1.00 4.5 1.0 7.5,  0.72 1.05 1.05 3.00 16.0 1.05];
    case 'male_T2DM'
        v  = [ 30 0.45 1.70 1.60 2.00 2.10 1.70 0.45 0.55 0.45 1.60];
        y0 = [ 30 0.10 0.35 22 1.70 72 0.75,  0.80 1.3 0.65 8.5 1.3 11.5, 0.48 1.55 1.45 2.10 32.0 1.45];
    otherwise
        error('qsp:params','Unknown state: %s', state);
end
names = qsp.param_names('state');
for i = 1:numel(names)
    P.(names{i}) = v(i);
end
P.y0 = y0(:);
P.state = state;
end

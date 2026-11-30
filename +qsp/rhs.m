function dydt = rhs(~, y, P)
%QSP.RHS  Right-hand side of the coupled 19-equation model (Supplement S1).
%   State order: 1 E2, 2 ERb, 3 PGC1a, 4 Mito, 5 ROS, 6 MnSOD, 7 dPsi,
%   8 AMPK, 9 FAO, 10 GlucOx, 11 Cer, 12 ColX, 13 Ee,
%   14 NO, 15 ET1, 16 MRes, 17 CFR, 18 IMR, 19 WS.
%   Layers are feedforward: Layer 2 reads the current Layer 1 values and
%   Layer 3 reads the current Layer 1-2 values. Steady states are identical
%   to solving the layers in sequence.
y = max(y, 0);
E2 = y(1); ERb = y(2); PGC = y(3); Mito = y(4); ROS = y(5); SOD = y(6); Psi = y(7);
AMPK = y(8); FAO = y(9); Glu = y(10); Cer = y(11); ColX = y(12); Ee = y(13);
NO = max(y(14), 0.001); ET1 = y(15); MR = y(16); CFR = y(17); IMR = y(18); WS = y(19);

% ---- Layer 1 ----
d1  = P.k_E2*(P.E2_ss - E2);
d2  = P.k_ERb_on*P.k_ERb_sens*E2*(1 - ERb) - P.k_ERb_off*ERb;
d3  = P.k_PGC_basal + P.k_PGC_ERb*ERb - P.k_PGC_deg*P.T2DM_factor*PGC;
d4  = 30*P.k_Mito_form*PGC - P.k_Mito_deg*P.mito_stress*Mito;
d5  = P.k_ROS_prod*P.ROS_drive + P.k_ROS_mito*P.T2DM_factor/(PGC + 0.1) ...
      - P.k_ROS_scav*SOD/100*ROS;
d6  = P.k_MnSOD_basal + P.k_MnSOD_ROS*ROS + P.k_MnSOD_PGC*PGC - P.k_MnSOD_deg*SOD;
d7  = P.k_Psi_form*Mito/30*PGC - P.k_Psi_ROS*ROS*Psi - P.k_Psi_deg*Psi;
% ---- Layer 2 ----
dPsi = max(1 - Psi/P.dPsi_ref, 0);
d8  = P.k_AMPK_basal + P.k_AMPK_dPsi*dPsi + P.k_AMPK_ROS*ROS - P.k_AMPK_deg*AMPK;
d9  = P.k_FAO_AMPK*AMPK*P.FA_overflow + P.k_FAO_PGC*PGC - P.k_FAO_deg*FAO ...
      - P.k_FAO_cer_inh*Cer*FAO;
d10 = P.k_Gluc_basal - P.k_Gluc_ins_res*P.T2DM_ins_res*Glu ...
      - P.k_Gluc_deg*Glu*FAO/(FAO + 0.5);
d11 = P.k_Cer_FA*P.FA_overflow*(1 - 0.4*P.estrogen_prot) + P.k_Cer_ROS*ROS - P.k_Cer_deg*Cer;
d12 = P.k_Col_ROS*ROS*(1 - 0.3*P.estrogen_prot) + P.k_Col_cer*Cer/10 - P.k_Col_deg*ColX;
d13 = P.k_Ee_Col*ColX + P.k_Ee_Cer*Cer/10 + 5*P.k_Ee_dPsi*dPsi - P.k_Ee_deg*Ee;
% ---- Layer 3 ----
d14 = P.k_NO_basal*P.eNOS_activity*P.vasc_estrogen - P.k_NO_cer_inh*Cer*NO ...
      - P.k_NO_ROS_scav*ROS*NO - P.k_NO_deg*NO;
d15 = P.k_ET1_basal*P.ET1_basal_mult + P.k_ET1_ROS*ROS + P.k_ET1_cer*Cer/10 ...
      - P.k_ET1_NO_inh*NO*ET1 - P.k_ET1_deg*ET1;
d16 = P.k_MRes_ET1*ET1 + P.k_MRes_colx*ColX - P.k_MRes_NO_dil*NO*MR - P.k_MRes_deg*MR;
d17 = -P.k_CFR_MRes*max(MR - 1, 0)*CFR - P.k_CFR_dPsi*dPsi*CFR + P.k_CFR_deg*(P.CFR_max - CFR);
d18 = P.k_IMR_MRes*MR + P.k_IMR_Ee*Ee - P.k_IMR_deg*IMR;
d19 = P.k_WS_Ee*Ee/10 + P.k_WS_IMR*IMR + P.k_WS_colx*ColX - P.k_WS_deg*WS;

dydt = [d1;d2;d3;d4;d5;d6;d7;d8;d9;d10;d11;d12;d13;d14;d15;d16;d17;d18;d19];
end

function c = classify(CFR, IMR)
%QSP.CLASSIFY  Hierarchical, mutually exclusive CMD classification (model-defined).
%   Assigned to the most severe category met:
%     Severe CMD : CFR < 1.5  or IMR > 40 U
%     CMD        : CFR < 2.0  or IMR > 25 U
%     Borderline : 2.0 <= CFR < 2.5 (and IMR <= 25 U)
%     Normal     : CFR >= 2.5 and IMR <= 25 U
if ~isfinite(CFR) || ~isfinite(IMR)
    c = 'NA';
elseif CFR < 1.5 || IMR > 40
    c = 'Severe CMD';
elseif CFR < 2.0 || IMR > 25
    c = 'CMD';
elseif CFR < 2.5
    c = 'Borderline';
else
    c = 'Normal';
end
end

function P = bound_state(P)
%QSP.BOUND_STATE  Apply physiological bounds to the bounded state-specific parameters.
%   eNOS_activity (eta_eNOS), vasc_estrogen (eps_v) and estrogen_prot (eps) are
%   fractions of the premenopausal healthy reference (F-Pre-H = 1.0), so they are
%   capped at 1.0 (and floored at 0). The cap is applied after any multiplier:
%   intervention scenarios (qsp.apply_drug), local and Morris sensitivity runs,
%   Monte Carlo draws and parameter swaps. With eps <= 1 the estrogen-protection
%   terms (1 - 0.4*eps) and (1 - 0.3*eps) in Eqs. 11-12 stay positive.
b = {'eNOS_activity', 'vasc_estrogen', 'estrogen_prot'};
for i = 1:numel(b)
    P.(b{i}) = min(1.0, max(0.0, P.(b{i})));
end
end

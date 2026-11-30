function P = apply_drug(P, d)
%QSP.APPLY_DRUG  Apply one intervention scenario (from qsp.drugs) to a parameter set.
%   Multipliers act on the named parameters; the bounded parameters
%   (eNOS_activity, vasc_estrogen, estrogen_prot) are then capped at 1.0
%   (qsp.bound_state).
f = fieldnames(d.m);
for i = 1:numel(f)
    P.(f{i}) = P.(f{i}) * d.m.(f{i});
end
P = qsp.bound_state(P);
end

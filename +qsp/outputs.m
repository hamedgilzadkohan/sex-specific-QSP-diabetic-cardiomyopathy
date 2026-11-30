function o = outputs(y, ref)
%QSP.OUTPUTS  Named outputs from a 19-element state vector.
%   o = qsp.outputs(y) returns raw model values.
%   o = qsp.outputs(y, yref) also returns values relative to a reference
%   state vector (normally the F-Pre-H steady state).
y = y(:);
names = qsp.var_names();
for i = 1:19, o.(names{i}) = y(i); end
% Composite indices (model-defined; Supplement S1)
o.CMD_L3 = (o.IMR/25) * (2.5/max(o.CFR, 0.1));                 % Layer 3 composite index
o.CMD_ME = max(0,(2.5 - o.CFR)/2.5) + max(0,(o.IMR - 10)/40) ...  % multi-endpoint composite index
         + max(0,(o.Ee - 8)/20);
o.Class  = qsp.classify(o.CFR, o.IMR);
if nargin > 1
    ref = ref(:);
    o.PGC1a_rel = y(3)/ref(3);
    o.Mito_pct  = 100*y(4)/ref(4);
    o.ROS_rel   = y(5)/ref(5);
end
end

function S = states()
%QSP.STATES  Identifiers, labels and plotting colors for the six sex-disease states.
%   Colors are from the Okabe-Ito colorblind-safe palette (plus one dark green).
S.ids    = {'female_pre_healthy','female_pre_T2DM','female_post_healthy', ...
            'female_post_T2DM','male_healthy','male_T2DM'};
S.labels = {'F-Pre-H','F-Pre-T2DM','F-Post-H','F-Post-T2DM','M-H','M-T2DM'};
S.colors = [ 86 180 233;   % F-Pre-H      sky blue
              0 114 178;   % F-Pre-T2DM   blue
            230 159   0;   % F-Post-H     orange
            213  94   0;   % F-Post-T2DM  vermillion
              0 158 115;   % M-H          bluish green
              0  77  64] / 255;  % M-T2DM dark green
S.n = numel(S.ids);
end

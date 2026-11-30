%% run_all.m  --  Reproduce every model result in the manuscript (model v2.0)
%  Usage: open MATLAB, set the Current Folder to this folder, and type  run_all
%  Requirements: base MATLAB only (no toolboxes). Tested on MATLAB R2026b
%  (Windows 64-bit); older releases have not been tested.
%  Output: a folder named 'results' next to this file, containing all CSV/MAT
%  result files, the figures (results/figures, PNG at 600 dpi and PDF, 7 in wide),
%  run_log.txt (everything printed to the Command Window) and Run_Manifest.csv.
%  After all scripts run, the principal numerical results are checked against
%  tests/expected_values.csv (qsp.verify; results in results/Verification.csv).
%  run_all ends with an error if any script fails or any check fails.
%  Expected runtime: about 10 minutes on a recent laptop (R2026b), mostly the
%  Monte Carlo analysis.
clear; close all; clc;
rs_root = fileparts(mfilename('fullpath'));
cd(rs_root); addpath(rs_root);
outdir = fullfile(rs_root, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end
quick = false;   % code-testing switch; must stay false for the real run
diary(fullfile(outdir, 'run_log.txt')); diary on;
fprintf('Sex-specific QSP model of diabetic cardiomyopathy -- model v2.0\n');
fprintf('Started: %s\nMATLAB: %s\nComputer: %s\n', datestr(now), version, computer);
rs_v = ver; fprintf('Installed products: %s\n', strjoin({rs_v.Name}, '; '));

rs_scripts = {'Script1_Baseline','Script2_Interventions','Script3_Sensitivity', ...
           'Script4_MonteCarlo','Script5_ParameterSwap'};
rs_status = cell(numel(rs_scripts), 3);
for rs_i = 1:numel(rs_scripts)
    rs_t0 = tic;
    try
        run(fullfile(rs_root, [rs_scripts{rs_i} '.m']));
        rs_status(rs_i,:) = {rs_scripts{rs_i}, 'OK', toc(rs_t0)/60};
    catch err
        rs_status(rs_i,:) = {rs_scripts{rs_i}, ['ERROR: ' err.message], toc(rs_t0)/60};
        fprintf(2, '\n*** %s failed: %s\n', rs_scripts{rs_i}, err.message);
        for rs_k = 1:numel(err.stack)
            fprintf(2, '    in %s at line %d\n', err.stack(rs_k).name, err.stack(rs_k).line);
        end
    end
    close all;
    % keep the shared variables that later scripts need
    outdir = fullfile(rs_root, 'results'); quick = false; %#ok<NASGU>
end
qsp.write_csv(fullfile(outdir, 'Run_Manifest.csv'), {'Script','Status','Minutes'}, rs_status);
fprintf('\n==== SUMMARY ====\n');
for rs_i = 1:size(rs_status,1), fprintf('%-24s %-10s %.1f min\n', rs_status{rs_i,1}, rs_status{rs_i,2}, rs_status{rs_i,3}); end
rs_nfail = qsp.verify(outdir, fullfile(rs_root, 'tests', 'expected_values.csv'));
rs_bad = sum(~strcmp(rs_status(:,2), 'OK'));
fprintf('Finished: %s\n', datestr(now));
diary off;
if rs_bad > 0
    error('run_all:script', '%d script(s) failed; see run_log.txt.', rs_bad);
end
if rs_nfail > 0
    error('run_all:verify', '%d numerical check(s) failed; see results/Verification.csv.', rs_nfail);
end
fprintf('All scripts completed and all numerical checks passed.\n');

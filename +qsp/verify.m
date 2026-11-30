function nfail = verify(outdir, expfile)
%QSP.VERIFY  Check principal numerical results against reference values.
%   nfail = qsp.verify(outdir, expfile) reads the reference table expfile
%   (columns: Check, File, Filter, Column, Expected, RelTol, AbsTol). For each
%   row it selects the single row of outdir/File that matches Filter
%   ('Col=value;Col=value') and compares Column with Expected:
%   pass if |observed - expected| <= max(AbsTol, RelTol*|expected|).
%   Results are written to outdir/Verification.csv; nfail is the number of
%   failed checks (a missing file, missing row or non-numeric value also fails).
[eh, E] = qsp.read_csv(expfile);
col = @(name) find(strcmp(eh, name));
iC = col('Check'); iF = col('File'); iFi = col('Filter'); iCo = col('Column');
iE = col('Expected'); iR = col('RelTol'); iA = col('AbsTol');
cache = struct('name', {}, 'hdr', {}, 'C', {});
rows = cell(size(E,1), 7); nfail = 0;
for r = 1:size(E,1)
    fname = E{r,iF}; obs = NaN; note = '';
    k = find(strcmp({cache.name}, fname), 1);
    if isempty(k)
        fp = fullfile(outdir, fname);
        if exist(fp, 'file')
            [h, C] = qsp.read_csv(fp);
        else
            h = {}; C = {}; note = 'file missing';
        end
        cache(end+1) = struct('name', fname, 'hdr', {h}, 'C', {C}); %#ok<AGROW>
        k = numel(cache);
    end
    h = cache(k).hdr; C = cache(k).C;
    if isempty(note)
        sel = true(size(C,1), 1);
        conds = strsplit(E{r,iFi}, ';');
        for c = 1:numel(conds)
            if isempty(strtrim(conds{c})), continue; end
            kv = strsplit(conds{c}, '=');
            j = find(strcmp(h, strtrim(kv{1})));
            if isempty(j), note = ['no column ' kv{1}]; sel(:) = false; break; end
            sel = sel & strcmp(C(:,j), strtrim(kv{2}));
        end
        j = find(strcmp(h, E{r,iCo}));
        if isempty(note) && isempty(j), note = ['no column ' E{r,iCo}]; end
        if isempty(note)
            if sum(sel) ~= 1
                note = sprintf('%d matching rows', sum(sel));
            else
                obs = str2double(C{sel, j});
            end
        end
    end
    ex = str2double(E{r,iE}); rt = str2double(E{r,iR}); at = str2double(E{r,iA});
    ok = isfinite(obs) && abs(obs - ex) <= max(at, rt*abs(ex));
    if ~ok, nfail = nfail + 1; end
    rows(r,:) = {E{r,iC}, fname, E{r,iCo}, ex, obs, ok, note};
end
qsp.write_csv(fullfile(outdir, 'Verification.csv'), ...
    {'Check','File','Column','Expected','Observed','Pass','Note'}, rows);
fprintf('\n==== NUMERICAL VERIFICATION ====\n');
for r = 1:size(rows,1)
    if rows{r,6}, s = 'pass'; else, s = 'FAIL'; end
    fprintf('  %-4s %-46s expected %-12.6g observed %-12.6g %s\n', s, rows{r,1}, rows{r,4}, rows{r,5}, rows{r,7});
end
fprintf('Verification: %d of %d checks passed.\n', size(rows,1) - nfail, size(rows,1));
end

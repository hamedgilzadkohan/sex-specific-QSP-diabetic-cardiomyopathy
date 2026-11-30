function write_csv(file, header, rows)
%QSP.WRITE_CSV  Write a header (cell) and rows (cell array, numbers or text) to CSV.
fid = fopen(file, 'w');
if fid < 0, error('qsp:write_csv','Cannot open %s', file); end
fprintf(fid, '%s\n', strjoin(header, ','));
for r = 1:size(rows,1)
    parts = cell(1, size(rows,2));
    for c = 1:size(rows,2)
        v = rows{r,c};
        if ischar(v)
            if any(v == ','), v = ['"' v '"']; end
            parts{c} = v;
        elseif islogical(v)
            parts{c} = sprintf('%d', v);
        elseif isempty(v) || ~isfinite(v)
            parts{c} = 'NaN';
        elseif v == round(v) && abs(v) < 1e9
            parts{c} = sprintf('%d', v);
        else
            parts{c} = sprintf('%.10g', v);   % 10 significant digits
        end
    end
    fprintf(fid, '%s\n', strjoin(parts, ','));
end
fclose(fid);
end

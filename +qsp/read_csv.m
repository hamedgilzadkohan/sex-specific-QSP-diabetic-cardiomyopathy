function [hdr, C] = read_csv(file)
%QSP.READ_CSV  Read a CSV written by qsp.write_csv into a header and a cell array of text.
%   Fields may be double-quoted (quoted fields may contain commas). Base MATLAB only.
fid = fopen(file, 'r');
if fid < 0, error('qsp:read_csv', 'Cannot open %s', file); end
hdr = split_line(fgetl(fid));
C = cell(0, numel(hdr));
while true
    ln = fgetl(fid);
    if ~ischar(ln), break; end
    if isempty(ln), continue; end
    f = split_line(ln);
    C(end+1, 1:numel(f)) = f; %#ok<AGROW>
end
fclose(fid);
end

function f = split_line(ln)
f = {}; cur = ''; q = false;
for i = 1:numel(ln)
    ch = ln(i);
    if ch == '"', q = ~q;
    elseif ch == ',' && ~q, f{end+1} = cur; cur = ''; %#ok<AGROW>
    else, cur(end+1) = ch; %#ok<AGROW>
    end
end
f{end+1} = cur;
end

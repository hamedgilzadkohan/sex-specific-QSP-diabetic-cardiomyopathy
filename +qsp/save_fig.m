function save_fig(h, outdir, name)
%QSP.SAVE_FIG  Save a figure as 600-dpi PNG and vector PDF at its print size (7 in wide).
if ~exist(outdir, 'dir'), mkdir(outdir); end
base = fullfile(outdir, name);
print(h, [base '.png'], '-dpng', '-r600');
print(h, [base '.pdf'], '-dpdf');
close(h);
end

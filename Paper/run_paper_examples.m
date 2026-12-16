% Recompute Table 1 from the supplied initial models using MATLAB and fmincon.
paperRoot = fileparts(mfilename('fullpath'));
outputDir = fullfile(paperRoot,'results','Table1',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
assert(~isfolder(outputDir),'Please choose a new output directory.');
fprintf('Writing Table 1 results to %s\n',outputDir);
summary = run_table1_scaled_barrier(paperRoot,outputDir);

function [tolerances,prestress] = run_sweeps()
% Recompute the Miura-ori tolerance and prestress sweeps in Tables 3 and 4.
root = fileparts(mfilename('fullpath'));
out = fullfile(root,'results','Sensitivity',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
assert(~isfolder(out));
mkdir(out);
fprintf('Writing sensitivity results to %s\n',out);
originalPath = path;
pathCleanup = onCleanup(@() path(originalPath)); %#ok<NASGU>
addpath(fullfile(root,'Table1','Common'),fullfile(root,'Sensitivity'),'-begin');
oldThreads = maxNumCompThreads(1);
threadCleanup = onCleanup(@() maxNumCompThreads(oldThreads)); %#ok<NASGU>

%% Vary one tolerance at a time while holding the physical model fixed.
optimality = [1e-2 1e-3 1e-4 1e-5 1e-6 1e-8 1e-10 1e-6];
constraint = [1e-7*ones(1,7) 1e-10];
tolerances = table;
for i = 1:numel(optimality)
    P = struct('Nstep',30,'optTol',optimality(i),'conTol',constraint(i), ...
        'stepTol',1e-12,'tolmech',1e-5,'tag',"tol"+i);
    for pattern = ["regular","perturbed"]
        fprintf('Tolerance setting %d of %d, %s\n',i,numel(optimality),pattern);
        f = run_miura_conv(root,out,pattern,P);
        m = miura_metrics(f);
        row = table(pattern,P.optTol,P.conTol,m.epsMaxPct,m.PiMaxPct,m.iters,m.nConverged, ...
            'VariableNames',{'example','optimalityTolerance','constraintTolerance', ...
            'maxStrainPercent','maxPlanarityPercent','iterations','convergedSteps'});
        tolerances = [tolerances;row]; %#ok<AGROW>
    end
end
writetable(tolerances,fullfile(out,'tolerances.csv'));

%% Vary prestress at constant axial rigidity and use the reference tolerances.
prestress = table;
for ratio = [1 0.1 0.01 0.001 0.0001 0]
    for pattern = ["regular","perturbed"]
        fprintf('Prestress ratio %g, %s\n',ratio,pattern);
        f = run_miura_ps(root,out,pattern,ratio,sprintf('r%g',ratio));
        m = miura_metrics(f);
        R = load(f,'energy','en_initial','k0','condKN');
        % Use EA for the energy denominator, including at zero prestress.
        dUmax = max(R.energy-R.en_initial)/R.k0(1);
        row = table(pattern,ratio,m.epsMaxPct,m.PiMaxPct,median(R.condKN(2:29)), ...
            m.iters,m.nConverged,dUmax,'VariableNames',{'example','ratio', ...
            'maxStrainPercent','maxPlanarityPercent','medianCondKN','iterations', ...
            'convergedSteps','dUmaxOverEA'});
        prestress = [prestress;row]; %#ok<AGROW>
    end
end
writetable(prestress,fullfile(out,'prestress.csv'));
end

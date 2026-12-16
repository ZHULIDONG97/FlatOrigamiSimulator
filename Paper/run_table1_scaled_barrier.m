function summary = run_table1_scaled_barrier(projectRoot,outputDir)
% Recompute the thirteen Table 1 examples in a fresh output directory.
codeDir = fullfile(projectRoot,'Table1');
originalPath = path;
pathCleanup = onCleanup(@() path(originalPath)); %#ok<NASGU>
addpath(codeDir,fullfile(codeDir,'Common'),fullfile(projectRoot,'Mars'),'-begin');
marsDir = fullfile(outputDir,'Mars');
singleVertexDir = fullfile(outputDir,'SingleVertex');
squareTwistDir = fullfile(outputDir,'SquareTwist');
kreslingDir = fullfile(outputDir,'Kresling');
miuraDir = fullfile(outputDir,'Miura');
for folder = [string(marsDir),string(singleVertexDir),string(squareTwistDir),string(kreslingDir),string(miuraDir)]
    if ~isfolder(folder)
        mkdir(folder);
    end
end

% Type 2 used MATLAB's default thread count in the reference calculation.
% Roundoff at the penalty switch can affect the terminal angle.
run_table1_kresling(projectRoot,kreslingDir,"kresling_type2");
oldThreads = maxNumCompThreads(1);
threadCleanup = onCleanup(@() maxNumCompThreads(oldThreads)); %#ok<NASGU>
run_single_vertex_table1(projectRoot,singleVertexDir);
run_table1_square_twist(projectRoot,squareTwistDir);
run_table1_kresling(projectRoot,kreslingDir,"kresling_type1");
run_table1_kresling(projectRoot,kreslingDir,"kresling_closed");
run_table1_miura(projectRoot,miuraDir);
% Use the same supports and control crease on the two Mars geometries.
fix = struct('X',47,'Y',[47 40],'Z',[47 40 44]);
controlFirst = 83;
alg = repmat({'sqp'},1,30);
for tag = ["regular","perturbed_free"]
    M = BuildEvans20Model(fullfile(projectRoot,'models',"evans20_cut_"+tag+".json"));
    assert(M.nv==104 && M.nei==168 && numel(M.unitInfo)==89 && all([M.unitInfo.superStable]));
    RunEvans20Fold(M,controlFirst,(1:M.nei)',30,fix,fullfile(marsDir,"mars_"+tag+".mat"), ...
        tag,struct('algorithmByStep',{alg},'signSteps',3));
end
summary = summarize_table1_scaled_barrier(outputDir);
assert(height(summary)==13 && sum(summary.nSteps)==820 && all(summary.nFirstOrder==summary.nSteps) && ...
    all(summary.nInfeasible==0),'Table 1 did not converge at every folding step.');
fprintf('Table 1 complete: %d cases, %d folding steps, %d solver iterations.\n', ...
    height(summary),sum(summary.nSteps),sum(summary.totalIterations));
end

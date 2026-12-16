function run_table1_square_twist(projectRoot,outputDir)
% Recompute the four original-prestress Square twist examples in Table 1.

%% Shared objective, solver and material settings.
nSteps = 50;
axialRigidity = 1e7;
prestressLevel = 1e7;
regularization = 0;
predictorTolerance = 1e-5;
centralEdges = 21:24;
assignments = pi*[
     1 -1 -1  1  1 -1 -1  1  1 -1  1 -1;
    -1  1  1 -1  1 -1 -1  1 -1  1  1 -1;
     1 -1  1 -1 -1  1  1 -1  1  1 -1  1];
%% Retain each published control schedule and solve with the scaled barrier.
for modelType = 1:4
    fprintf('Table 1 Square twist Type %d, original prestress, OptTol 1e-6.\n',modelType);
    if modelType==1
        result = solveSquareTwistND([],centralEdges,centralEdges,'uniform',pi, ...
            nSteps,axialRigidity,prestressLevel,regularization,predictorTolerance,prestressLevel);
    else
        initialControl = 24;
        if modelType==2
            initialControl = centralEdges;
        end
        result = solveSquareTwistND(assignments(modelType-1,:)',initialControl, ...
            centralEdges,'mountainValley',[],nSteps,axialRigidity,prestressLevel, ...
            regularization,predictorTolerance,prestressLevel);
    end
    assert(result.options.OptimalityTolerance==1e-6 && result.options.StepTolerance==1e-12);
    assert(abs(result.options.InitBarrierParam*result.energyDivisor-0.1)<1e-14);
    result.modelType = modelType;
    result.sourceScript = fullfile(projectRoot,'Table1','run_table1_square_twist.m');
    save(fullfile(outputDir,sprintf('square_twist_type%d.mat',modelType)),'result');
    fprintf('Type %d complete. First-order %d/%d, total solver iterations %d.\n', ...
        modelType,nnz(result.exitflag_iter==1),nSteps,sum(result.iterations));
end
end

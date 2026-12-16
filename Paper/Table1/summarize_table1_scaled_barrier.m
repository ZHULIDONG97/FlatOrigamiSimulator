function updatedCases = summarize_table1_scaled_barrier(outputDir)
% Recompute all requested Table 1 metrics from the saved returned geometries.

examples = ["Single vertex Type 1","Single vertex Type 2","Regular Miura-ori", ...
    "Perturbed Miura-ori","Mars Original","Mars Perturbed","Square twist Type 1","Square twist Type 2", ...
    "Square twist Type 3","Square twist Type 4","Unclosed Kresling Type 1", ...
    "Unclosed Kresling Type 2","Closed Kresling"];
files = ["SingleVertex/single_vertex_type1.mat","SingleVertex/single_vertex_type2.mat", ...
    "Miura/miura_regular.mat","Miura/miura_perturbed.mat", ...
    "Mars/mars_regular.mat","Mars/mars_perturbed_free.mat", ...
    "SquareTwist/square_twist_type1.mat","SquareTwist/square_twist_type2.mat", ...
    "SquareTwist/square_twist_type3.mat","SquareTwist/square_twist_type4.mat", ...
    "Kresling/kresling_type1.mat","Kresling/kresling_type2.mat","Kresling/kresling_closed.mat"];
summary = table;
firstOrderSummary = table;
byStep = table;
for iCase = 1:numel(examples)
    sourceFile = string(fullfile(outputDir,files(iCase)));
    assert(isfile(sourceFile),'Missing completed run %s.',sourceFile);
    S = load(sourceFile);
    if isfield(S,'result')
        S = S.result;
    elseif isfield(S,'M')
        % The Mars solver stores the reference geometry separately.
        S.vertices = S.M.vertices;
        S.C = S.M.C;
        S.L0_1 = S.M.L0_1;
        S.k0 = S.M.k0;
        S.faces_v = S.M.faces_v;
        S.options = S.stepOptions;
        S.exitflag_iter = S.exitflag;
    end
    assert(S.options.OptimalityTolerance==1e-6 && S.options.StepTolerance==1e-12);
    history = S.XYZ_iter(:);
    nSteps = numel(history);
    assert(~any(cellfun(@isempty,history)));
    initial = S.vertices;
    if isfield(S,'xyzInitial')
        initial = S.xyzInitial;
    end
    initialLength = vecnorm(S.C*initial,2,2);
    invRest = diag(S.L0_1);
    rest = 1./invRest;
    assert(all(rest>0) && all(S.k0==S.k0(1)));
    D = S.k0(1)*max(initialLength);
    assert(abs(D-S.energyDivisor)<eps(D)*4);
    if strcmp(S.options.Algorithm,'sqp')
        initialBarrier = NaN;
    else
        initialBarrier = S.options.InitBarrierParam;
    end
    if isfield(S,'initialBarrierParam')
        initialBarrier = S.initialBarrierParam;
    end
    if ismember(examples(iCase),["Regular Miura-ori","Perturbed Miura-ori"])
        assert(initialBarrier==1e-12 && S.options.InitBarrierParam==initialBarrier);
    elseif ~strcmp(S.options.Algorithm,'sqp')
        assert(abs(initialBarrier*D-0.1)<1e-14);
    end
    faces = S.faces_v;
    if ~iscell(faces)
        faces = num2cell(faces,2);
    end
    flag = S.exitflag_iter(:);
    iterations = S.iterations(:);
    optimality = S.firstOrderOptimality(:);
    violation = S.constraintViolation(:);
    feasible = violation<=S.options.ConstraintTolerance;
    firstOrder = feasible & flag==1;
    assert(all(optimality(firstOrder)<=1e-6));
    planarity = zeros(nSteps,1);
    peakPanel = zeros(nSteps,1);
    strain = zeros(nSteps,1);
    peakMember = zeros(nSteps,1);
    deltaEnergy = zeros(nSteps,1);
    controlError = zeros(nSteps,1);
    solverAlgorithm = repmat(string(S.options.Algorithm),nSteps,1);
    if isfield(S,'solverAlgorithm')
        solverAlgorithm = S.solverAlgorithm(:);
    end
    branchIndex = ones(nSteps,1);
    branchStep = (1:nSteps)';
    if isfield(S,'branchIndex')
        branchIndex = S.branchIndex(:);
        branchStep = S.branchStep(:);
    end
    lambda = zeros(nSteps,1);
    if isfield(S,'lambdaHistory')
        lambda = S.lambdaHistory(:);
    elseif isfield(S,'lamda')
        lambda(:) = S.lamda;
    end
    previous = initial;
    for step = 1:nSteps
        if branchStep(step)==1
            previous = initial;
        end
        xyz = history{step};
        assert(all(isfinite(xyz),'all'));
        dl = vecnorm(S.C*xyz,2,2)-initialLength;
        [strain(step),peakMember(step)] = max(100*abs(dl./initialLength));
        deltaEnergy(step) = sum(S.k0(:).*invRest.*dl.*(initialLength-rest+0.5*dl));
        % Regularization acts on this correction's physical free displacement.
        regularization = lambda(step)*sum((xyz-previous).^2,'all');
        assert(abs((deltaEnergy(step)+regularization)/D-S.scaledObjective(step))<1e-10, ...
            'Objective/geometry mismatch in %s step %d.',sourceFile,step);
        panelIndices = zeros(numel(faces),1);
        for f = 1:numel(faces)
            panel = xyz(faces{f},:);
            centered = panel-mean(panel,1);
            [~,~,basis] = svd(centered,'econ');
            denominator = sum((panel-panel([2:end 1],:)).^2,'all');
            assert(denominator>0);
            panelIndices(f) = 100*sum((centered*basis(:,end)).^2)/denominator;
        end
        [planarity(step),peakPanel(step)] = max(panelIndices);
        controlError(step) = norm(S.rotangle_iter(S.controlHistory{step},step+1)-S.targetHistory{step},inf);
        assert(controlError(step)<=violation(step)+1e-7);
        previous = xyz;
    end
    nFirstOrder = nnz(firstOrder);
    nFlag2 = nnz(flag==2);
    nInfeasible = nnz(~feasible);
    totalIterations = sum(iterations);
    [planarityPeak,planarityStep] = max(planarity);
    planarityPanel = peakPanel(planarityStep);
    optimalityAtPlanarityPeak = optimality(planarityStep);
    flagAtPlanarityPeak = flag(planarityStep);
    [strainPeak,strainStep] = max(strain);
    maxDeltaEnergy = max([0;deltaEnergy]);
    etaU = maxDeltaEnergy/(S.k0(1)*max(rest));
    terminalAlgorithm = solverAlgorithm(end);
    terminalFlag = flag(end);
    terminalOptimality = optimality(end);
    terminalControlResidualRad = controlError(end);
    terminalIterations = iterations(end);
    terminalStrainPercent = strain(end);
    % Include every internal crease at the last configuration of each folding branch.
    branchEnds = find([diff(branchIndex)~=0;true]);
    flatAngleErrorDeg = rad2deg(max(abs(abs(S.rotangle_iter(:,branchEnds+1))-pi),[],'all'));
    example = examples(iCase);
    if example=="Closed Kresling"
        flatAngleErrorDeg = NaN;
    end
    sourceFile = files(iCase);
    optimalityTolerance = S.options.OptimalityTolerance;
    constraintTolerance = S.options.ConstraintTolerance;
    summary = [summary;table(example,nSteps,nFirstOrder,nFlag2,nInfeasible,totalIterations, ...
        planarityPeak,planarityStep,planarityPanel,optimalityAtPlanarityPeak,flagAtPlanarityPeak, ...
        strainPeak,strainStep,maxDeltaEnergy,etaU,terminalFlag,terminalOptimality, ...
        terminalControlResidualRad,flatAngleErrorDeg,optimalityTolerance,constraintTolerance,initialBarrier,sourceFile, ...
        terminalAlgorithm,terminalIterations,terminalStrainPercent)]; %#ok<AGROW>
    selected = find(firstOrder);
    [firstOrderPlanarity,k] = max(planarity(selected));
    firstOrderPlanarityStep = selected(k);
    firstOrderPeakOptimality = optimality(firstOrderPlanarityStep);
    firstOrderPeakStrain = max(strain(selected));
    firstOrderIterations = sum(iterations(selected));
    firstOrderSummary = [firstOrderSummary;table(example,nFirstOrder,firstOrderIterations, ...
        firstOrderPlanarity,firstOrderPlanarityStep,firstOrderPeakOptimality,firstOrderPeakStrain)]; %#ok<AGROW>
    reason = strings(nSteps,1);
    reason(flag==1) = "First-order and constraint tolerances satisfied";
    reason(flag==2) = "Step tolerance reached with feasible constraints";
    reason(flag==-2) = "Terminated without satisfying feasibility";
    assert(all(strlength(reason)>0));
    rows = table(repmat(example,nSteps,1),(1:nSteps)',branchIndex,branchStep,flag,reason, ...
        iterations,optimality,violation,feasible,firstOrder,planarity,peakPanel,strain,peakMember, ...
        deltaEnergy,controlError,lambda,solverAlgorithm,'VariableNames',{'example','step','branchIndex','branchStep', ...
        'exitflag','terminationReason','iterations','firstOrderOptimality','constraintViolation', ...
        'feasible','firstOrder','maxPlanarityPercent','maxPlanarityPanel','maxStrainPercent', ...
        'maxStrainMember','deltaEnergy','controlResidualRad','lambda','solverAlgorithm'});
    byStep = [byStep;rows]; %#ok<AGROW>
end
assert(height(summary)==13 && height(byStep)==820);
writetable(summary,fullfile(outputDir,'table1_summary.csv'));
updatedCases = renamevars(summary,'flatAngleErrorDeg','etaFlatDeg');

writetable(firstOrderSummary,fullfile(outputDir,'table1_first_order_summary.csv'));
writetable(byStep,fullfile(outputDir,'table1_by_step.csv'));
save(fullfile(outputDir,'table1_statistics.mat'),'summary','firstOrderSummary','byStep');
disp(summary(:,1:13));
end

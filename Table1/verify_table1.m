function [runs,paired] = verify_table1(mode)
%VERIFY_TABLE1 Recompute Table 1 terminal errors with reduced or expanded control sets.
% Each solve uses the same penultimate state for a given case and direction.
if nargin==0, mode="both"; end
mode = string(validatestring(mode,{'reduced','expanded','both','retained'}));
if mode=="retained", mode="reduced"; end  % Legacy option for the first column.
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
oldPath = path;
pathCleanup = onCleanup(@()path(oldPath));
addpath(fullfile(root,'Common'),fullfile(root,'Mars'),'-begin')
threads = maxNumCompThreads;
threadCleanup = onCleanup(@()maxNumCompThreads(threads));
load(fullfile(here,'penultimate.mat'),'cases')
outputDir = fullfile(here,'results');
if ~isfolder(outputDir), mkdir(outputDir); end

%% Recompute the predictor and corrector independently for each control set
rows = cell(numel(cases),1);
for j = 1:numel(cases)
    p = cases(j);
    name = string(p.name);
    % Match the reference run at the nearly singular Kresling endpoint.
    if name=="K2", maxNumCompThreads(6); else, maxNumCompThreads(1); end
    if startsWith(name,"Mars")
        if name=="MarsOriginal", pattern="regular"; else, pattern="perturbed"; end
        p.M = MarsModel(pattern);
        assert(isequal(p.M.MVassign,p.mv))
    end
    assert(isequal(size(p.start),size(p.M.vertices)) && numel(p.previous)==numel(p.mv))
    assert(size(p.M.iRotation,1)==numel(p.mv) && all(abs(p.mv)==pi))
    [reduced,expanded] = controlSets(name,p.M);
    assert(all(ismember(reduced,expanded)) && numel(expanded)>numel(reduced))
    assert(numel(unique(expanded))==numel(expanded) && all(ismember(expanded,1:numel(p.mv))))
    [options,barrier] = solverSettings(name,p.M);
    sets = mode;
    if mode=="both", sets = ["reduced","expanded"]; end
    stepRows = cell(numel(sets),1);
    for k = 1:numel(sets)
        symmetry = [];
        switch sets(k)
            case "reduced"
                control = reduced;
                % Only K2 uses the 22 symmetry equations in the reduced run.
                symmetry = p.sym;
            case "expanded"
                control = expanded;
        end
        stepRows{k} = solveTerminal(p,control,symmetry,options,barrier,sets(k));
    end
    rows{j} = vertcat(stepRows{:});
end
runs = vertcat(rows{:});
runs.Passed = runs.Flag==1 & runs.Opt<=1e-6 & runs.Viol<=runs.Tol & runs.WrongMV==0 & ...
    isfinite(runs.EtaDeg) & isfinite(runs.Opt) & isfinite(runs.Viol);
singleTwist = ismember(runs.Case,["ST1","ST2"]) & runs.Run=="reduced";
if any(~runs.Passed & ~singleTwist)
    disp(runs(~runs.Passed,:))
    error('verify_table1:Convergence','Check solver diagnostics and MV signs before reporting errors.')
end
if any(~runs.Passed)
    warning('verify_table1:SingleCrease','A single-crease trial failed. See the individual diagnostics.')
end

%% Report the worse of the two single-vertex directions in each column
paired = table();
if mode=="both"
    names = ["SV1";"SV2";"MiuraRegular";"MiuraPerturbed";"MarsOriginal"; ...
        "MarsPerturbed";"ST1";"ST2";"ST3";"ST4";"K1";"K2"];
    paired = table(names,zeros(size(names)),zeros(size(names)),zeros(size(names)), ...
        zeros(size(names)),'VariableNames',{'Case','ReducedCount','ExpandedCount', ...
        'ReducedDeg','ExpandedDeg'});
    paired.PaperRun = repmat("expanded",size(names));
    for j = 1:numel(names)
        r = runs(runs.Case==names(j) & runs.Run=="reduced",:);
        e = runs(runs.Case==names(j) & runs.Run=="expanded",:);
        assert(isequal(r.Step,e.Step) && height(r)==1+startsWith(names(j),"SV"))
        paired.ReducedCount(j) = r.Controls(1);
        paired.ExpandedCount(j) = e.Controls(1);
        if all(r.Passed)
            paired.ReducedDeg(j) = max(r.EtaDeg);
        else
            paired.ReducedDeg(j) = NaN;
        end
        paired.ExpandedDeg(j) = max(e.EtaDeg);
    end
    summary = paired;
    if any(isnan(paired.ReducedDeg))
        summary.ReducedDeg = compose("%.15g",paired.ReducedDeg);
        summary.ReducedDeg(isnan(paired.ReducedDeg)) = "—";
    end
    writetable(summary,fullfile(outputDir,'table1_paired.csv'),'Encoding','UTF-8')
    writetable(runs,fullfile(outputDir,'terminal_runs.csv'))
else
    writetable(runs,fullfile(outputDir,"terminal_"+mode+".csv"))
end
end

function [reduced,expanded] = controlSets(name,M)
% Indices refer to rows of iRotation, not to rows of the full edge list.
switch name
    case {"SV1","SV2"}
        reduced = 1;
        expanded = [1;2];
    case {"MiuraRegular","MiuraPerturbed"}
        reduced = 136;                 % Edge 176 in the full edge list
        expanded = (91:180)';           % The 90 zigzag creases
    case {"MarsOriginal","MarsPerturbed"}
        reduced = marsTerminalControls(M,83,"reduced");
        expanded = marsTerminalControls(M,83,"expanded");
    case {"ST1","ST2","ST3","ST4"}
        % Edge 24 alone versus all four central edges (21 through 24).
        reduced = 12;
        expanded = (9:12)';
    case "K1"
        % Keep the 36 diagonal creases, then add the 33 vertical creases.
        reduced = (58:93)';
        expanded = (25:93)';
    case "K2"
        reduced = (58:93)';
        % Replace the 22 symmetry equations by targets on the horizontal creases.
        expanded = [reduced;(1:2:23)';(2:2:24)'];
    otherwise
        error('verify_table1:Model','Unknown case %s.',name)
end
end

function [options,barrier] = solverSettings(name,M)
algorithm = 'interior-point';
if startsWith(name,"Mars") || name=="K1", algorithm = 'sqp'; end
tol = 1e-6;
if startsWith(name,"SV"), tol = 1e-8; end
if startsWith(name,["Miura","Mars"]), tol = 1e-7; end
iterations = 100000;
if startsWith(name,["SV","ST"]), iterations = 10000; end
options = optimoptions('fmincon','Algorithm',algorithm,'Display','none', ...
    'SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true, ...
    'OptimalityTolerance',1e-6,'StepTolerance',1e-12,'ConstraintTolerance',tol, ...
    'MaxIterations',iterations,'MaxFunctionEvaluations',100*iterations);
barrier = [];
if startsWith(name,"Miura"), barrier = 1e-12; end
if startsWith(name,"ST")
    options.InitBarrierParam = 0.1/(M.k0(1)*max(vecnorm(M.C*M.vertices,2,2)));
end
end

function row = solveTerminal(p,control,A,options,barrier,runName)
% Form the linear predictor using the final controls and any retained symmetry.
name = string(p.name);
M = p.M;
C = M.C;
R = M.iRotation;
V = M.vertices;
x = p.start;
nv = size(V,1);
nc = size(R,1);
[Tf,nfix] = TransformationFixed(p.fix.X,p.fix.Y,p.fix.Z,nv);
free = Tf(nfix+1:end,:)*(1:3*nv)';
target = p.mv(control);
increment = target-p.previous(control);
K = tangentStiff(x(:,1),x(:,2),x(:,3),C,M.L0_1,M.k0,Tf);
J = TransformationD2R(nc,nv,R,x(:,1),x(:,2),x(:,3));
Jfree = J(:,free);
B = Jfree(control,:);
b = zeros(size(A,1),1);
if ~isempty(A)
    B = [B;A*Jfree];
    increment = [increment;b];
end
tolmech = 1e-5;
dp = pinv(B,tolmech)*increment;
N = null(B,tolmech);
Kfree = K(free,free);
H = N'*Kfree*N;
rhs = N'*Kfree*dp;
if isempty(N)
    guess = dp;
elseif startsWith(name,"SV") || rank(H,tolmech)<size(H,1)
    guess = dp-N*(pinv(H,tolmech)*rhs);
elseif startsWith(name,"ST")
    % Keep the multiplication order of the square-twist path solver.
    guess = dp-N*inv(H)*N'*Kfree*dp; %#ok<MINV>
else
    guess = dp-N*(H\rhs);
end

% Correct the same step with the original scaled objectives. The K2 penalty
% was switched off after increment 54, so all terminal penalties are zero.
if startsWith(name,"ST")
    L = max(vecnorm(C*V,2,2));
    U = V/L;
    current = x/L;
    bar = C*U;
    lengths = sqrt(sum(bar.^2,2));
    EA = (M.k0.*L)./(M.k0(1)*L);
    invHat = L*M.L0_1;
    q = EA.*(diag(invHat)-1./lengths);
    stress = C'*diag(q)*C;
    force = C'*(q.*bar);
    objective = @(u)shiftedEnergy(u,current,U,C,free,bar,lengths,EA,stress,force);
    constraints = @(u)GeoCon_FF(u,current(:,1),current(:,2),current(:,3), ...
        control,nc,R,zeros(nfix,1),Tf,nv,p.previous,[],[],target,nfix);
    options.HessianFcn = @(u,dual)squareLagrangianHessian( ...
        u,dual,current,C,invHat,EA,free,R(control,:));
    [d,~,flag,info] = fmincon(objective,guess/L,[],[],[],[],[],[],constraints,options);
    du = L*d;
else
    [du,~,flag,info] = scaledFoldCorrector(guess,x,V,C,M.k0,M.L0_1,Tf, ...
        zeros(nfix,1),R,p.previous,control,target,A,b,0,options,[],barrier);
end

% Evaluate every internal crease, including those left uncontrolled.
x(free) = x(free)+du;
angle = RotationAngle_unwrap(nc,R,x(:,1),x(:,2),x(:,3),p.previous);
errors = rad2deg(abs(abs(angle)-pi));
eta = max(errors);
wrong = nnz(sign(angle)~=sign(p.mv));
fprintf('%s step %d, %s: %d controls, %.10g deg, exit %d, MV errors %d\n', ...
    name,p.step,runName,numel(control),eta,flag,wrong)
row = table(name,p.step,runName,numel(control),size(A,1),eta,wrong,flag, ...
    info.iterations,info.firstorderopt,info.constrviolation,options.ConstraintTolerance, ...
    strjoin(string(control(:)')," "),'VariableNames',{'Case','Step','Run','Controls', ...
    'Sym','EtaDeg','WrongMV','Flag','Iter','Opt','Viol','Tol','ControlIDs'});
end

function [f,g] = shiftedEnergy(du,xyz,xyzInitial,C,freeDofs, ...
    barInitial,lengthInitial,EA,initialStress,initialForce)
% Evaluate (U-U_init)/(EA_ref L_ref) and its exact scaled gradient.
xyz(freeDofs) = xyz(freeDofs)+du(:);
deltaX = xyz-xyzInitial;
deltaBar = C*deltaX;
bar = barInitial+deltaBar;
lengths = sqrt(sum(bar.^2,2));
deltaLengths = sum(deltaBar.*(2*barInitial+deltaBar),2)./(lengths+lengthInitial);
materialWeight = EA./lengthInitial;
deltaForce = initialStress*deltaX;
f = sum(deltaX.*(initialForce+0.5*deltaForce),'all') + ...
    0.5*sum(materialWeight.*deltaLengths.^2);
if nargout>1
    force = initialForce+deltaForce+C'*((materialWeight.*deltaLengths./lengths).*bar);
    g = force(freeDofs);
end
end

function H = squareLagrangianHessian(du,multipliers,xyz,C,invL0,EA,freeDofs,control)
% Assemble objective and angular-constraint curvature in scaled coordinates.
xyz(freeDofs) = xyz(freeDofs)+du(:);
nv = size(xyz,1);
H = tangentStiff(xyz(:,1),xyz(:,2),xyz(:,3),C,invL0,EA,[]);
for iCrease = 1:size(control,1)
    if multipliers.eqnonlin(iCrease) == 0
        continue
    end
    nodes = control(iCrease,:);
    hingeDofs = reshape(nodes(:)+(0:2)*nv,[],1);
    H(hingeDofs,hingeDofs) = H(hingeDofs,hingeDofs) + ...
        multipliers.eqnonlin(iCrease)*creaseAngleHessian(xyz,nodes);
end
H = (H(freeDofs,freeDofs)+H(freeDofs,freeDofs)')/2;
end

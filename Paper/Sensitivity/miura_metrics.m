function T = miura_metrics(f)
% Rigidity indicators of one Miura run (same definitions as Table 1).
R = load(f); C = R.C; L0 = vecnorm(C*R.xyzInitial,2,2);
ns = R.completedSteps; eps = zeros(1,ns); Pi = zeros(1,ns); dE = zeros(1,ns);
invRest = diag(R.L0_1); rest = 1./invRest; D = R.energyDivisor;
for s = 1:ns
    X = R.XYZ_iter{s};
    dl = vecnorm(C*X,2,2)-L0; eps(s) = max(abs(dl)./L0);
    dE(s) = sum(R.k0(:).*invRest.*dl.*(L0-rest+0.5*dl));   % as summarize_table1_scaled_barrier
    F = R.faces_v; if ~iscell(F), F = num2cell(F,2); end
    for k = 1:numel(F)
        v = F{k}; v = v(v>0); P = X(v,:); Pc = P-mean(P,1); [~,~,W] = svd(Pc,0); nrm = W(:,3);
        Pi(s) = max(Pi(s), sum((Pc*nrm).^2)/sum(vecnorm(P-circshift(P,-1),2,2).^2));
    end
end
relativeEnergy = NaN;
if R.en_initial>0, relativeEnergy = max(dE)/R.en_initial; end
T = struct('epsMaxPct',100*max(eps),'PiMaxPct',100*max(Pi), ...
    'etaU',max(dE)/D,'maxdUU0',relativeEnergy, ...
    'etaFlatDeg',rad2deg(max(abs(abs(R.rotangle_iter(:,ns+1))-pi))), ...
    'iters',sum(R.iterations(1:ns)),'nConverged',nnz(R.exitflag_iter(1:ns)>0),'ns',ns, ...
    'maxOpt',max(R.firstOrderOptimality(1:ns)),'maxViol',max(R.constraintViolation(1:ns)));
end

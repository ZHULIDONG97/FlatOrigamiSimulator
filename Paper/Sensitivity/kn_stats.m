function [condKN, lamMinRel, nZero] = kn_stats(reduced, tolmech)
% Spectral statistics of the reduced tangent stiffness K_N = N'*K_t*N of the predictor.
if isempty(reduced), condKN = NaN; lamMinRel = NaN; nZero = 0; return; end
ev = eig((reduced+reduced')/2);
lmax = max(abs(ev));
condKN = lmax/max(min(abs(ev)), eps*lmax);
lamMinRel = min(ev)/lmax;
nZero = nnz(abs(ev) < tolmech*max(1,lmax));
end

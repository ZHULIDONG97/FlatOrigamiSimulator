function [T, nf] = TransformationFixed(fixX, fixY, fixZ, n)
%TRANSFORMATIONFIXED Move constrained degrees of freedom to the front.

constrained = [fixX(:); fixY(:) + n; fixZ(:) + 2*n];
if any(constrained < 1 | constrained > 3*n) || numel(unique(constrained)) ~= numel(constrained)
    error('TransformationFixed:InvalidConstraints', ...
        'Fixed degree-of-freedom indices must be unique and within 1:3*n.');
end

constrained = sort(constrained);
isFree = true(3*n, 1);
isFree(constrained) = false;
order = [constrained; find(isFree)];
T = sparse(1:3*n, order, 1, 3*n, 3*n);
nf = numel(constrained);
end

function [c, cgrad] = MVSignConstraint(rotangle, Jfree, mountainValleySign)
%MVSIGNCONSTRAINT Enforce the requested mountain-valley angle signs.

if isempty(mountainValleySign)
    c = [];
    cgrad = [];
    return
end
if numel(mountainValleySign) ~= numel(rotangle)
    error('MVSignConstraint:InvalidSize', ...
        'The mountain-valley sign vector must match the crease count.');
end

c = -mountainValleySign(:) .* rotangle;
cgrad = -Jfree' .* mountainValleySign(:)';
end

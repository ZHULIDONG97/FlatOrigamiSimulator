function rotangle = RotationAngle_unwrap(nei, iRotation, x, y, z, rotangleHistory)
%ROTATIONANGLE_UNWRAP Continue fold angles across the +/-pi branch cut.

rotangle = RotationAngle(nei, iRotation, x, y, z);
previous = rotangleHistory(:, end);
delta = rotangle - previous;
rotangle(delta > pi) = rotangle(delta > pi) - 2*pi;
rotangle(delta < -pi) = rotangle(delta < -pi) + 2*pi;
end

function rotangle = RotationAngle(nei, iRotation, x, y, z)
%ROTATIONANGLE Compute signed fold angles for all interior creases.

rotangle = zeros(nei, 1);
for i = 1:nei
    nodes = iRotation(i, :);
    p1 = [x(nodes(1)), y(nodes(1)), z(nodes(1))];
    p2 = [x(nodes(2)), y(nodes(2)), z(nodes(2))];
    p3 = [x(nodes(3)), y(nodes(3)), z(nodes(3))];
    p4 = [x(nodes(4)), y(nodes(4)), z(nodes(4))];

    r12 = p1 - p2;
    r32 = p3 - p2;
    r34 = p3 - p4;
    normal1 = cross(r32, r12);
    normal2 = cross(r32, r34);

    rotangle(i) = atan2((cross(normal2, normal1) / r32) * norm(r32), ...
        dot(normal2, normal1));
end
end

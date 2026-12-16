function Drawpaper(x, y, z, sides, creases, faces_v, ...
    neo, nei, iRotation, rotangle_iter)
%DRAWPAPER Draw origami faces, boundary edges, and crease lines.
%
% Positive folding angle: blue dashed line
% Negative folding angle: red dashed line
% Nearly zero folding angle: gray solid line
% Boundary edge: black solid line

Rotangle = RotationAngle_unwrap( ...
    nei, iRotation, x, y, z, rotangle_iter);

Rotangle = Rotangle(:);

ax = gca;
cla(ax);
hold(ax, 'on');

% Convert coordinate arrays to column vectors.
x = x(:);
y = y(:);
z = z(:);

%% Precompute interpolation weights

persistent weight00 weight10 weight11 weight01

if isempty(weight00)

    n = 5;

    u = linspace(0, 1, n);
    v = linspace(0, 1, n);

    [U, V] = meshgrid(u, v);

    weight00 = (1-U).*(1-V);
    weight10 = U.*(1-V);
    weight11 = U.*V;
    weight01 = (1-U).*V;

end

%% Draw faces

faceCount = numel(faces_v);

surfaceHandles = gobjects(faceCount, 1);
surfaceIndex = 0;

for j = 1:faceCount

    face_v = faces_v{j};
    face_v = face_v(:)';

    if numel(face_v) == 4

        % Define the four control points.
        P00 = [x(face_v(1)), y(face_v(1)), z(face_v(1))];
        P10 = [x(face_v(2)), y(face_v(2)), z(face_v(2))];
        P11 = [x(face_v(3)), y(face_v(3)), z(face_v(3))];
        P01 = [x(face_v(4)), y(face_v(4)), z(face_v(4))];

        % Calculate the bilinear surface coordinates.
        X = weight00*P00(1) + ...
            weight10*P10(1) + ...
            weight11*P11(1) + ...
            weight01*P01(1);

        Y = weight00*P00(2) + ...
            weight10*P10(2) + ...
            weight11*P11(2) + ...
            weight01*P01(2);

        Z = weight00*P00(3) + ...
            weight10*P10(3) + ...
            weight11*P11(3) + ...
            weight01*P01(3);

    elseif numel(face_v) == 3

        % Create a triangular surface.
        X = [ ...
            x(face_v(1)), x(face_v(2)); ...
            x(face_v(3)), x(face_v(3))];

        Y = [ ...
            y(face_v(1)), y(face_v(2)); ...
            y(face_v(3)), y(face_v(3))];

        Z = [ ...
            z(face_v(1)), z(face_v(2)); ...
            z(face_v(3)), z(face_v(3))];

    else

        % Skip invalid faces.
        continue

    end

    surfaceIndex = surfaceIndex + 1;

    surfaceHandles(surfaceIndex) = surf( ...
        ax, X, Y, Z, ...
        'FaceColor', 'white', ...
        'EdgeColor', 'none');

end

surfaceHandles = surfaceHandles(1:surfaceIndex);

%% Draw boundary edges with one plot3 call

if neo > 0

    sideEdges = sides(1:neo, :);

    drawEdgeGroup( ...
        ax, sideEdges, x, y, z, ...
        'k', '-', 2);

end

%% Classify crease lines according to folding angles

if nei > 0

    creaseEdges = creases(1:nei, :);
    creaseAngles = Rotangle(1:nei);

    angleTolerance = 0.01;

    positiveEdges = creaseEdges( ...
        creaseAngles > angleTolerance, :);

    negativeEdges = creaseEdges( ...
        creaseAngles < -angleTolerance, :);

    flatEdges = creaseEdges( ...
        abs(creaseAngles) <= angleTolerance, :);

    % Draw positive-angle creases.
    drawEdgeGroup( ...
        ax, positiveEdges, x, y, z, ...
        'b', '--', 1);

    % Draw negative-angle creases.
    drawEdgeGroup( ...
        ax, negativeEdges, x, y, z, ...
        'r', '--', 1);

    % Draw nearly flat creases.
    drawEdgeGroup( ...
        ax, flatEdges, x, y, z, ...
        [0.5, 0.5, 0.5], '-', 1);

end

%% Configure surface lighting

if ~isempty(surfaceHandles)

    set(surfaceHandles, ...
        'FaceLighting', 'phong', ...
        'DiffuseStrength', 0.5, ...
        'AmbientStrength', 0.6);

    light( ...
        'Parent', ax, ...
        'Position', [10, -50, 50], ...
        'Style', 'infinite');

end

hold(ax, 'off');

end


function drawEdgeGroup( ...
    ax, edges, x, y, z, ...
    lineColor, lineStyle, lineWidth)
%DRAWEDGEGROUP Draw disconnected edges using one plot3 object.
%
% NaN values separate individual edges and prevent MATLAB from
% connecting one edge to the next edge.

if isempty(edges)
    return
end

edgeStart = edges(:, 1);
edgeEnd = edges(:, 2);

separator = nan(size(edgeStart));

edgeX = [ ...
    x(edgeStart), ...
    x(edgeEnd), ...
    separator]';

edgeY = [ ...
    y(edgeStart), ...
    y(edgeEnd), ...
    separator]';

edgeZ = [ ...
    z(edgeStart), ...
    z(edgeEnd), ...
    separator]';

plot3( ...
    ax, ...
    edgeX(:), ...
    edgeY(:), ...
    edgeZ(:), ...
    'Color', lineColor, ...
    'LineStyle', lineStyle, ...
    'LineWidth', lineWidth);

end

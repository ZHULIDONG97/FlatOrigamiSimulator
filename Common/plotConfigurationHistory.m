function plotConfigurationHistory(XYZHistory, sides, creases, faces, ...
    iRotation, initialRotationAngles, rotationAngleHistory, scaleFactor, ...
    viewAngle, axisLimits)
%PLOTCONFIGURATIONHISTORY Draw equilibrated states after the solver finishes.

if isempty(XYZHistory)
    return
end
if ~isempty(axisLimits) && ~isequal(size(axisLimits), [3 2])
    error('plotConfigurationHistory:InvalidAxisLimits', ...
        'axisLimits must be empty or a 3-by-2 matrix.');
end
if ~isempty(axisLimits) ...
        && (any(~isfinite(axisLimits), 'all') ...
        || any(axisLimits(:,1) >= axisLimits(:,2)))
    error('plotConfigurationHistory:InvalidAxisLimits', ...
        'Each axis limit must contain finite, increasing values.');
end

% Normalize histories that either include or omit the initial configuration.
initialRotationAngles = initialRotationAngles(:);
if size(rotationAngleHistory, 1) ~= numel(initialRotationAngles)
    error('plotConfigurationHistory:AngleRowMismatch', ...
        'The initial and iteration angle histories must have equal row counts.');
end
if size(rotationAngleHistory, 2) == numel(XYZHistory)
    angleHistory = [initialRotationAngles, rotationAngleHistory];
elseif size(rotationAngleHistory, 2) == numel(XYZHistory) + 1
    angleHistory = rotationAngleHistory;
    if norm(angleHistory(:,1) - initialRotationAngles, inf) > 1e-10
        error('plotConfigurationHistory:InitialAngleMismatch', ...
            'The first angle-history column must equal the initial angles.');
    end
else
    error('plotConfigurationHistory:InvalidAngleHistory', ...
        'rotationAngleHistory must contain one angle column per state, optionally plus the initial state.');
end

figure(100);
for iteration = 1:numel(XYZHistory)
    coordinates = XYZHistory{iteration};
    if isempty(coordinates) || size(coordinates, 2) ~= 3
        error('plotConfigurationHistory:InvalidCoordinates', ...
            'Each XYZHistory entry must be a nonempty matrix with three columns.');
    end
    historyEnd = iteration + 1;
    Drawpaper(scaleFactor*coordinates(:,1), scaleFactor*coordinates(:,2), ...
        scaleFactor*coordinates(:,3), sides, creases, faces, ...
        size(sides,1), size(creases,1), iRotation, ...
        angleHistory(:,1:historyEnd));
    set(gcf, 'Color', 'w');
    axis off; axis equal; axis tight;
    if ~isempty(axisLimits)
        xlim(axisLimits(1,:));
        ylim(axisLimits(2,:));
        zlim(axisLimits(3,:));
    end
    view(viewAngle);
    title(sprintf('Equilibrated iteration %d/%d', ...
        iteration, numel(XYZHistory)));
    drawnow;
end
end

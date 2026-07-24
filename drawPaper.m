function drawPaper(x, y, z, edges, faces)
%DRAWPAPER Draw origami faces and crease/boundary edges efficiently.
%   FACES may be a numeric matrix (zero/NaN padded rows are allowed) or a
%   cell array whose cells contain vertex indices. Quadrilateral faces use
%   the original 5-by-5 bilinear surface interpolation.

persistent interpolationWeights

axesHandle = gca;
cla(axesHandle)
hold(axesHandle, 'on')

x = x(:);
y = y(:);
z = z(:);
coordinates = [x, y, z];

% Normalize face connectivity once so graphics can be created in batches.
if iscell(faces)
    faceCount = numel(faces);
else
    faceCount = size(faces, 1);
end

vertexLists = cell(faceCount, 1);
for faceIndex = 1:faceCount
    if iscell(faces)
        vertexLists{faceIndex} = faces{faceIndex}(:)';
    else
        vertexIndices = faces(faceIndex, :);
        vertexLists{faceIndex} = vertexIndices( ...
            ~isnan(vertexIndices) & vertexIndices ~= 0);
    end
end

emptyFaces = cellfun('isempty', vertexLists);
quadrilateralFaces = cellfun(@numel, vertexLists) == 4;
polygonLists = vertexLists(~emptyFaces & ~quadrilateralFaces);
faceObjects = gobjects(0, 1);

% Combine all bilinear quadrilaterals into one NaN-separated surface.
if any(quadrilateralFaces)
    quadrilateralIndices = vertcat(vertexLists{quadrilateralFaces});
    quadrilateralCount = size(quadrilateralIndices, 1);

    if isempty(interpolationWeights)
        parameter = linspace(0, 1, 5);
        [u, v] = meshgrid(parameter, parameter);
        weight00 = (1-u).*(1-v);
        weight10 = u.*(1-v);
        weight11 = u.*v;
        weight01 = (1-u).*v;
        interpolationWeights = [weight00(:), weight10(:), ...
            weight11(:), weight01(:)];
    end

    cornerX = reshape(x(quadrilateralIndices(:)), ...
        quadrilateralCount, 4);
    cornerY = reshape(y(quadrilateralIndices(:)), ...
        quadrilateralCount, 4);
    cornerZ = reshape(z(quadrilateralIndices(:)), ...
        quadrilateralCount, 4);
    interpolatedX = reshape(interpolationWeights*cornerX', ...
        5, 5, quadrilateralCount);
    interpolatedY = reshape(interpolationWeights*cornerY', ...
        5, 5, quadrilateralCount);
    interpolatedZ = reshape(interpolationWeights*cornerZ', ...
        5, 5, quadrilateralCount);

    surfaceWidth = 6*quadrilateralCount - 1;
    surfaceX = nan(5, surfaceWidth);
    surfaceY = nan(5, surfaceWidth);
    surfaceZ = nan(5, surfaceWidth);
    blockColumns = (1:5)' + 6*(0:quadrilateralCount-1);
    blockColumns = blockColumns(:);
    surfaceX(:, blockColumns) = reshape(interpolatedX, 5, []);
    surfaceY(:, blockColumns) = reshape(interpolatedY, 5, []);
    surfaceZ(:, blockColumns) = reshape(interpolatedZ, 5, []);

    faceObjects(end+1, 1) = surf(axesHandle, surfaceX, surfaceY, ...
        surfaceZ, 'FaceColor', 'white', 'EdgeColor', 'none');
end

% Combine all remaining polygonal faces into one patch object.
if ~isempty(polygonLists)
    polygonSizes = cellfun(@numel, polygonLists);
    polygonFaces = nan(numel(polygonLists), max(polygonSizes));
    polygonVertices = zeros(sum(polygonSizes), 3);
    vertexOffset = 0;
    for polygonIndex = 1:numel(polygonLists)
        polygonSize = polygonSizes(polygonIndex);
        localVertices = vertexOffset + (1:polygonSize);
        polygonVertices(localVertices, :) = ...
            coordinates(polygonLists{polygonIndex}, :);
        polygonFaces(polygonIndex, 1:polygonSize) = localVertices;
        vertexOffset = vertexOffset + polygonSize;
    end
    faceObjects(end+1, 1) = patch('Parent', axesHandle, ...
        'Vertices', polygonVertices, 'Faces', polygonFaces, ...
        'FaceColor', 'white', 'EdgeColor', 'none');
end

% Draw all disconnected edges with one line object using NaN separators.
if ~isempty(edges)
    edgeStart = edges(:, 1);
    edgeEnd = edges(:, 2);
    separators = nan(size(edgeStart));
    edgeX = [x(edgeStart), x(edgeEnd), separators]';
    edgeY = [y(edgeStart), y(edgeEnd), separators]';
    edgeZ = [z(edgeStart), z(edgeEnd), separators]';
    plot3(axesHandle, edgeX(:), edgeY(:), edgeZ(:), ...
        'k-', 'LineWidth', 0.5);
end

axis(axesHandle, 'equal')
axis(axesHandle, 'vis3d')
if ~isempty(faceObjects)
    set(faceObjects, 'FaceLighting', 'phong', 'DiffuseStrength', 0.5, ...
        'AmbientStrength', 0.6);
    light('Parent', axesHandle, 'Position', [0, 0, 100], ...
        'Style', 'infinite');
end
end

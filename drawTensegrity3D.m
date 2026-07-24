function drawTensegrity3D(cables, struts, bars, vertices, x, y, z, highlightNodes)
%DRAWTENSEGRITY3D Draw cables, struts, optional bars, and spherical nodes.
%   Pass [] for BARS or HIGHLIGHTNODES when the example does not use them.

cla
hold on

drawMembers(cables, x, y, z, 0.1, 20, [0, 0, 1]);
drawMembers(struts, x, y, z, 0.3, 50, [1, 0, 0]);
drawMembers(bars, x, y, z, 0.1, 50, [0.5, 0.5, 0.5]);

defaultNodeColor = [0.5, 0.5, 0.5];
highlightColor = [0.8500, 0.3250, 0.0980];
for nodeIndex = 1:size(vertices, 1)
    if ismember(nodeIndex, highlightNodes)
        color = highlightColor;
    else
        color = defaultNodeColor;
    end
    mysphere(x(nodeIndex), y(nodeIndex), z(nodeIndex), 0.5, 50, color);
end

surfaces = findobj(gca, 'Type', 'surface');
if ~isempty(surfaces)
    set(surfaces, 'FaceLighting', 'phong', 'DiffuseStrength', 0.5, ...
        'AmbientStrength', 0.6);
    light('Position', [-1, 1, 1], 'Style', 'infinite');
end
end

function drawMembers(members, x, y, z, radius, resolution, color)
for memberIndex = 1:size(members, 1)
    node1 = members(memberIndex, 1);
    node2 = members(memberIndex, 2);
    mycylinder(x(node1), y(node1), z(node1), ...
        x(node2), y(node2), z(node2), radius, resolution, color);
end
end

function plotConfigurationHistory(XYZHistory, edges, faces, scaleFactor, ...
    viewAngle, axisLimits)
%PLOTCONFIGURATIONHISTORY Draw equilibrated states after the solver finishes.

if isempty(XYZHistory)
    return
end

figure(100);
for iteration = 1:numel(XYZHistory)
    coordinates = XYZHistory{iteration};
    drawPaper(scaleFactor*coordinates(:,1),scaleFactor*coordinates(:,2), ...
        scaleFactor*coordinates(:,3),edges,faces);
    set(gcf,'Color','w');
    axis off; axis equal; axis tight;
    if ~isempty(axisLimits)
        xlim(axisLimits(1,:));
        ylim(axisLimits(2,:));
        zlim(axisLimits(3,:));
    end
    view(viewAngle);
    title(sprintf('Equilibrated iteration %d/%d', ...
        iteration,numel(XYZHistory)));
    drawnow;
end
end

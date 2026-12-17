% Model and simulate a Mars tessellation with nonconvex panels.
clear
clc
close all

%% Geometry and folding controls
pattern = "regular";    % "regular" or "perturbed"
prestressLevel = 1e7;
axialStiffness = 1e7;
Nstep = 30;
controlCrease = 83;     % Row in the interior crease list
terminalMode = "expanded"; % "retained" (1), "rim65" (65), "expanded" (168)
signSteps = 3;
fixX = 47;
fixY = [47 40];
fixZ = [47 40 44];
plotIterations = true;
viewAngle = [35 52];

%% Assemble the model and trace the folding path
model = MarsModel(pattern,prestressLevel,axialStiffness);
[XYZ_iter,rotangle_iter,energy,exitflag_iter,en_initial] = ...
    solveMarsFold(model,Nstep,controlCrease,signSteps,fixX,fixY,fixZ,terminalMode);
terminalCreases = marsTerminalControls(model,controlCrease,terminalMode);
etaFlatDeg = rad2deg(max(abs(abs(rotangle_iter(:,end))-pi)));
fprintf('Final controls: %d. Maximum flat-fold error: %.8g degrees.\n', ...
    numel(terminalCreases),etaFlatDeg);

%% Replay the folded configurations using the shared renderer
if plotIterations
    % Triangulate larger polygons for display only. Creases and members stay unchanged.
    displayFaces = model.faces_v;
    for f = numel(displayFaces):-1:1
        nodes = displayFaces{f}(:);
        if numel(nodes)<=4, continue; end
        idx = (1:numel(nodes))';
        panelMesh = delaunayTriangulation(model.vertices(nodes,1:2),[idx circshift(idx,-1)]);
        triangles = nodes(panelMesh.ConnectivityList(isInterior(panelMesh),:));
        displayFaces = [displayFaces(1:f-1); num2cell(triangles,2); displayFaces(f+1:end)];
    end
    plotConfigurationHistory(XYZ_iter,model.sides,model.creases,displayFaces, ...
        model.iRotation,rotangle_iter(:,1),rotangle_iter,1,viewAngle,[]);
end

figure('Color','w');
plot(0:Nstep,[en_initial energy],'LineWidth',1.5);
xlabel('Folding increment');
ylabel('Strain energy');
grid on

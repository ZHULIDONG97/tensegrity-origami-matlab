% Simulate rigid folding of the quadrilateral Resch pattern.
clear
clc
close all
projectRoot = fileparts(mfilename('fullpath'));
addpath(projectRoot);
plotIterations = true;
%% tensegrity modeling

xx=repmat(-(5-1)/2:(5-1)/2,5,1);
xx=reshape(xx',1,numel(xx));
yy=repmat(-2:2,5,1);
yy=reshape(yy,1,numel(yy));
xy=[xx',yy'];
xy=setdiff(xy,[-2 2;-2 -2;2 -2;2 2],"rows");

vertices=[xy zeros(size(xy,1),1)];


edges_quad1 = [4 9; 9 10; 10 5;5 4];
edges_quad2 = [15 19; 19 20; 20 16; 16 15];
edges_quad3 = [2 6; 6 7; 7 3; 3 2];
edges_quad4 = [12 17; 17 18; 18 13; 13 12];

edges_center = [11 16; 11 17; 11 12; 11 7; 11 6; 11 5; 11 10; 11 15; 16 17; 12 7; 6 5; 10 15];
edges_outer1 = [14 19; 14 15; 14 10; 14 9];
edges_outer2 = [21 18; 21 17; 21 16; 21 20];
edges_outer3 = [8 3; 8 7; 8 12; 8 13];
edges_outer4 = [1 4; 1 5; 1 6; 1 2];

edges = [edges_quad1;edges_quad2;edges_quad3;edges_quad4;edges_center;edges_outer1;edges_outer2;edges_outer3;edges_outer4];


[faces_v, faces_e, vertices_outer_idx, vertices_outer,vertices_inner_idx, ...
    vertices_inner, sides_idx ,sides, creases_idx, creases] = generateReschFaces(vertices, edges);

x=vertices(:,1);
y=vertices(:,2);
z=vertices(:,3);
figure;
hold on
for k = 1:size(edges,1)
    idx_start = edges(k, 1);
    idx_end = edges(k, 2);
    if ismember(k,sides_idx)
    plot3([x(idx_start), x(idx_end)], [y(idx_start), y(idx_end)],...
        [z(idx_start), z(idx_end)], 'k-', 'LineWidth', 0.5);
    else
         plot3([x(idx_start), x(idx_end)], [y(idx_start), y(idx_end)],...
        [z(idx_start), z(idx_end)], 'k--', 'LineWidth', 0.5);
    end
end
axis off; axis equal; axis tight;

% define number and sequence
nv=size(vertices,1);
ne=size(edges,1);
neo=size(sides,1);
nei=size(creases,1);
iR = 1:nei; % Rotation angle index

%divide 4-side and 3-side faces
lengths = cellfun(@numel, faces_v);
faces_idx4 = find(lengths == 4);
faces_idx3 = find(lengths == 3);
nf4=size(faces_idx4,1);

% tensegrity modeling
ns=0;
struts=[];
for i=1:size(faces_v,1)
    if ismember(i,faces_idx4)
    vertex_idx=cell2mat(faces_v(i,:));
    edge_idx=cell2mat(faces_e(i,:));
    x=vertices(vertex_idx,1);
    y=vertices(vertex_idx,2);
    z=vertices(vertex_idx,3);
    C=[1	-1	0	0;
        0	1	-1	0;
        0	0	1	-1;
        -1	0	0	1;
        1	0	-1	0;
        0	1	0	-1];
    Ct=C';
    u = C*x;
    v = C*y;
    w = C*z;
    l = (u.^2 + v.^2 + w.^2) .^0.5;
    D = [Ct.*(u./l)'; Ct.*(v./l)'; Ct.*(w./l)'];
    Sf=null(D);
    q=sign(Sf(1))*Sf./l;
    % assembly
    qunits(i,edge_idx(1:4))=q(1:4);

    ns=ns+1;
    struts(ns,:)=[vertex_idx(1),vertex_idx(3)];
    qunits(i,ne+ns)=q(5);
    ns=ns+1;
    struts(ns,:)=[vertex_idx(2),vertex_idx(4)];
    qunits(i,ne+ns)=q(6);
    elseif ismember(i,faces_idx3)
        edge_idx=cell2mat(faces_e(i,:));
        qunits(i,edge_idx)= 0 ;
    end        
end

q0=sum(qunits,1);
CON=[edges;struts];
nm=size(CON,1);

C=zeros(nm,nv);
for i = 1:nm      % connectivity matrix
    C( i, CON(i,1) ) = 1;
    C( i, CON(i,2) ) = -1;
end

x=vertices(:,1);
y=vertices(:,2);
z=vertices(:,3);


%%  define indices of four vertices that decide rotation angle
iRotation=zeros(nei,4);
for i=1:nei
i_e=creases_idx(i);
i2_v=edges(i_e,1);
i3_v=edges(i_e,2);
iface=find(cellfun(@(x) any(x == i_e), faces_e));
face1_e= cell2mat(faces_e(iface(1),:));
face2_e= cell2mat(faces_e(iface(2),:));
edges1=edges(face1_e,:);
edges2=edges(face2_e,:);

% counterclockwise find node 1/4
   [row2,~]=find(edges1==i2_v);
   [row3,~]=find(edges1==i3_v);
   icc=intersect(row2,row3);
   if icc==1
       icc=length(edges1);
   else
       icc=icc-1;
   end
   i1_v=setdiff(edges1(icc,:),[i2_v i3_v]);

   [row2,~]=find(edges2==i2_v);
   [row3,~]=find(edges2==i3_v);
   icc=intersect(row2,row3);
   if icc==1
       icc=length(edges2);
   else
       icc=icc-1;
   end
   i4_v=setdiff(edges2(icc,:),[i2_v i3_v]);

x1=x(i1_v);  y1=y(i1_v);  z1=z(i1_v);
x2=x(i2_v);  y2=y(i2_v);  z2=z(i2_v);
x3=x(i3_v);  y3=y(i3_v);  z3=z(i3_v);

r12=[x1-x2,y1-y2,z1-z2];
r32=[x3-x2,y3-y2,z3-z2];

Fabn=cross(r32,r12);
if Fabn(3)>0
    iRotation(i,1)=i1_v;
    iRotation(i,2)=i2_v;
    iRotation(i,3)=i3_v;
    iRotation(i,4)=i4_v;
else
    iRotation(i,1)=i1_v;
    iRotation(i,2)=i3_v;
    iRotation(i,3)=i2_v;
    iRotation(i,4)=i4_v;
end
end

%% initial mechanical settings
plevel=1e7; %prestress level
q=plevel*q0;
tolmech=1e-3; %mechanism tolerence
maxstep=0.1; %max step of form-finding
lambda=1e3; %weight of J12 relative to K22 in constrained form-finding

placestrut=find(q<0);
placebar=find(q==0);
placecable=find(q>0);

struts=CON(placestrut,:);
bars=CON(placebar,:);
cables=CON(placecable,:);

k0 = zeros(length(q),1);
k0([placestrut placebar])=1e7; %axial stiffness of struts
k0(placecable)=1e7;

q_initial=q;

x0=x;
y0=y;
z0=z;
u = C*x;
v = C*y;
w = C*z;
l = (u.^2 + v.^2 + w.^2) .^0.5;
L=diag(l);
L0_1 = inv(diag(k0))*diag(q) + inv(diag(l));
l0_1 = diag(L0_1);
en0 = 0.5*trace(diag(k0)*(L-inv(L0_1)).^2*L0_1);
Rotangle_initial = RotationAngle(nei,iRotation,x,y,z);

con=[];


figure(1);
hold on
for k = 1:ne
    idx_start = edges(k, 1);
    idx_end = edges(k, 2);

    if ismember(k,[13 16 9 10 2 3 7 8])
    plot3([x(idx_start), x(idx_end)], [y(idx_start), y(idx_end)],...
        [z(idx_start), z(idx_end)], 'r--', 'LineWidth', 0.5);
    elseif ismember(k,sides_idx)
          plot3([x(idx_start), x(idx_end)], [y(idx_start), y(idx_end)],...
       [z(idx_start), z(idx_end)], 'k-', 'LineWidth', 1);
    else
       plot3([x(idx_start), x(idx_end)], [y(idx_start), y(idx_end)],...
       [z(idx_start), z(idx_end)], 'k--', 'LineWidth', 0.5);
    end


end
set(gcf, 'Color', 'w')
axis off; axis equal; axis tight;
view([0,90])

figure(2);
drawTensegrity3D(cables, struts, bars, vertices, 10*x, 10*y, 10*z,con);
set(gcf, 'Color', 'w')
axis off; axis equal; axis tight;
view([0,90])

UniformView=[0,90];
figure(3);
drawPaper(10*x,10*y,10*z,edges,faces_v);
set(gcf, 'Color', 'w')
axis off; axis equal; axis tight;
view(UniformView)
drawnow

%% bifurcation

iconC = [13 16 9 10 2 3 7 8];
% 6 8 16
iconR = zeros(length(iconC),1);
for i=1:length(iconC)
   iconR(i)=find(creases_idx==(iconC(i)));
end

tic


fixX = 6;
fixY = [6 16];
fixZ = [6 16 12];

stepratio = 0.01;
numSteps = round(1/stepratio);

[Tf, nf] = TransformationFixed(fixX, fixY, fixZ, nv);
[K, ~, ~, ~] = tangentStiffness(x, y, z, C, L0_1, k0, Tf);
nodeSequence = Tf * (1:3*nv)';
freeSequence = nodeSequence(nf+1:end);
dtheta = stepratio * (0.5*(-pi)*ones(8,1));
dk = zeros(nf,1);
d = zeros(3*nv,1);
Rotangle_iter = zeros(nei,numSteps);
energy = zeros(1,numSteps);
XYZ_iter = cell(1,numSteps);
previousRotangle = Rotangle_initial;

% Fold
for iter = 1:numSteps
     % target rotation angles
     fprintf('Step %d/%d\n',iter,numSteps);


    J = TransformationD2R(nei,nv,iRotation,x,y,z);
    J12 = J(iconR,freeSequence);
    K22 = K(freeSequence,freeSequence);
    Pk = eye(size(K22, 2)) - pinv(K22,tolmech)*K22;

    % folding path linear prediction
    du=Pk*pinv(J12*Pk,tolmech)*dtheta;
    dt = [dk; du];
    d(nodeSequence) = dt;

    x = x + d(1:nv);
    y = y + d(nv+1 : 2*nv);
    z = z + d(2*nv +1 : 3*nv);
    x=real(x);
    y=real(y);
    z=real(z);
    % form-finding
   [x, y, z, en, K] = formFindingConstrained(x, y, z, nv, nf, k0, ...
    C, Tf, L0_1, maxstep,dk,nei,iRotation,iconR,lambda);

    [~, ~, ~, ft] = tangentStiffness(x, y, z, C, L0_1, k0, Tf);
    terminate=norm(ft(nf+1:3*nv));
    fprintf([' terminate=',num2str(terminate)])
    deltaEnergy=en-en0;
    fprintf([' energy variation=',num2str(deltaEnergy),'\n'])

    x=real(x);
    y=real(y);
    z=real(z);
    XYZ=[x y z];

    %crease rotation angle
    Rotangle = RotationAngle_unwrap(nei,iRotation,x,y,z,previousRotangle);

    Rotangle_iter(:,iter)=Rotangle;
    previousRotangle=Rotangle;
    energy(iter) = en;
    XYZ_iter{iter}= XYZ;

end

elapsedSeconds = toc;
fprintf('Quadrilateral Resch simulation completed in %.3f s.\n', elapsedSeconds);

if plotIterations
    plotConfigurationHistory(XYZ_iter,edges,faces_v,10,UniformView, ...
        [-30 30; -30 30; -30 30]);
end

%% plot strain energy
figure;
plot(0:numSteps,[en0 energy],'LineWidth',1.5)
xlabel('Iteration')
ylabel('Strain energy')
grid on
fontsize(15,'points');



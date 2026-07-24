% Simulate rigid folding of the hexagonal Resch pattern.
clear
clc
close all
projectRoot = fileparts(mfilename('fullpath'));
addpath(projectRoot);
plotIterations = true;
%% tensegrity modeling

theta = (0:6)*2*pi/6;
xx =  cos(theta);
yy =  sin(theta);
vertices_hex=[(xx(1:6))' (yy(1:6))' zeros(6,1)];

center_hex1 = [1/2 (5/6)*sqrt(3) 0];
center_hex2 = [-3/2 -(1/6)*sqrt(3) 0];
center_hex3 = [1 -(2/3)*sqrt(3) 0];

vertices_hex1 = vertices_hex + center_hex1;
vertices_hex2 = vertices_hex + center_hex2;
vertices_hex3 = vertices_hex + center_hex3;

center = [0 0 0];
outer1 = [-1 (2/3)*sqrt(3) 0];
outer2 = [-1/2 -(5/6)*sqrt(3) 0];
outer3 = [3/2 (1/6)*sqrt(3) 0];

vertices = [vertices_hex1;vertices_hex2;vertices_hex3;center;outer1;outer2;outer3];


edges_hex1 = [1 2; 2 3; 3 4; 4 5; 5 6; 6 1];
edges_hex2 = edges_hex1+6;
edges_hex3 = edges_hex2+6;

edges_center = [19 6; 19 5; 19 8; 19 7; 19 16; 19 15;];
edges_outer1 = [20 4;20 9;20 8; 20 5];
edges_outer2 = [21 16; 21 7;21 12;21 17];
edges_outer3 = [22 6; 22 15; 22 14; 22 1];
edges_link = [; 5 8; 7 16; 15 6];

edges = [edges_hex1;edges_hex2;edges_hex3;edges_center;edges_outer1;edges_outer2;edges_outer3;edges_link];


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

%divide 6-side and 3-side faces
lengths = cellfun(@numel, faces_v);
faces_idx6 = find(lengths == 6);
faces_idx3 = find(lengths == 3);
nf6=size(faces_idx6,1);

% tensegrity modeling
ns=0;
struts=[];
for i=1:size(faces_v,1)
    if ismember(i,faces_idx6)
    vertex_idx=cell2mat(faces_v(i,:));
    edge_idx=cell2mat(faces_e(i,:));
    x=vertices(vertex_idx,1);
    y=vertices(vertex_idx,2);
    z=vertices(vertex_idx,3);
    C=[1 -1	0 0 0 0;
       0 1 -1 0 0 0;
       0 0 1 -1 0 0;
       0 0 0 1 -1 0;
       0 0 0 0 1 -1;
       1 0 0 0 0 -1;
       1 0 0 -1 0 0;
       0 1 0 0 -1 0;
       0 0 1 0 0 -1];
    Ct=C';
    u = C*x;
    v = C*y;
    w = C*z;
    l = (u.^2 + v.^2 + w.^2) .^0.5;
    D = [Ct.*(u./l)'; Ct.*(v./l)'; Ct.*(w./l)'];
    Sf=null(D);
    q=sign(Sf(1))*Sf./l;
    % assembly
    qunits(i,edge_idx(1:6))=q(1:6);

    ns=ns+1;
    struts(ns,:)=[vertex_idx(1),vertex_idx(4)];
    qunits(i,ne+ns)=q(7);
    ns=ns+1;
    struts(ns,:)=[vertex_idx(2),vertex_idx(5)];
    qunits(i,ne+ns)=q(8);
    ns=ns+1;
    struts(ns,:)=[vertex_idx(3),vertex_idx(6)];
    qunits(i,ne+ns)=q(9);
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
    
    if ismember(k,[4 5 7 12 14 15])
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

iconC = [4 5 7 12 14 15];
% 6 8 16
iconR = zeros(length(iconC),1);
for i=1:length(iconC)
   iconR(i)=find(creases_idx==(iconC(i)));
end

tic

fixX = 7;
fixY = [7 15];
fixZ = [7 15 5];

stepratio = 0.01;
numSteps = round(1/stepratio);

[Tf, nf] = TransformationFixed(fixX, fixY, fixZ, nv);
[K, ~, ~, ~] = tangentStiffness(x, y, z, C, L0_1, k0, Tf);
nodeSequence = Tf * (1:3*nv)';
freeSequence = nodeSequence(nf+1:end);
dtheta = stepratio * (0.5*(-pi)*ones(6,1));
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
fprintf('Hexagonal Resch simulation completed in %.3f s.\n', elapsedSeconds);

if plotIterations
    plotConfigurationHistory(XYZ_iter,edges,faces_v,10,UniformView, ...
        [-30 30; -30 30; -30 30]);
end

%% plot final configuration
figure(3);
drawPaper(10*x,10*y,10*z,edges,faces_v);
set(gcf, 'Color', 'w')
axis off; axis equal; axis tight;
xlim([-30 30]); ylim([-30 30]); zlim([-30 30]);
view(UniformView)
drawnow


%% plot rotation angle 

markcrease_idx = [19 20];
markcrease = zeros(length(markcrease_idx),1);
for i=1:length(markcrease_idx)
   markcrease(i)=find(creases_idx==(markcrease_idx(i)));
end

figure;
hold on
scatter(0:iter,[Rotangle_initial(markcrease), Rotangle_iter(markcrease,1:iter)])
ylim([-pi, pi]) 

yticks(-2*pi:pi/2:2*pi) 
yticklabels({'-2\pi','-3\pi/2','-\pi','-\pi/2','0', '\pi/2', '\pi', '3\pi/2', '2\pi'})
ylabel('Rotation angles')
xlabel('Iteration')
grid on
fontsize(15,'points');


%% 

itheta1 =  markcrease(1);
itheta2 =  markcrease(2);

for i = 1:iter
    a = Rotangle_iter(itheta1,i);
    b = Rotangle_iter(itheta2,i);
    theta1(1,i) = a;
    theta2(1,i) = b;
    theta2_a(1,i) = 4*atan(-tan(a/4)/(2+sqrt(3)));
end

    theta2_a_initial = 0;
    theta2_initial=0;
    theta1_initial=0;
figure;
hold on
    scatter([theta1_initial theta1],[theta2_initial theta2])
    plot([theta1_initial theta1],[theta2_a_initial theta2_a],'--')
    axis equal 
    grid on

%% plot strain energy
figure;
plot(0:numSteps,[en0 energy],'LineWidth',1.5)
xlabel('Iteration')
ylabel('Strain energy')
grid on
fontsize(15,'points');



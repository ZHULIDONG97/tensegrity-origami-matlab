% Simulate the crease-controlled folding path of square-twist Type 4.
clear
clc
close all
projectRoot = fileparts(mfilename('fullpath'));
addpath(projectRoot);
plotIterations = true;

%% tensegrity modeling
% Nodes 1-12 lie on the boundary; nodes 13-16 form the central square.
vertices = [
     -2, -2, 0;
     2,  -2, 0;
     2,  2,  0;
     -2, 2,  0;
     0,  -2, 0;
     1,  -2, 0;
     2,  0,  0;
     2,  1,  0;
     0,  2,  0;
     -1, 2,  0;
     -2, 0,  0;
     -2, -1, 0;
     0,  -1, 0;
     1,  0,  0;
     0,  1,  0;
     -1, 0,  0;
     ];

sides = [
     1 5; 
     5 6; 
     6 2; 
     2 7; 
     7 8; 
     8 3;
     3 9; 
     9 10; 
     10 4;
     4 11; 
     11 12; 
     12 1];

creases = [ 
    5 13; 
    6 14;
    7 14; 
    8 15;
    9 15; 
    10 16;
    11 16; 
    12 13;
    13 14; 
    14 15;
    15 16;
    16 13];

edges=[sides;creases];

faces_v = [
    1 5 13 12;
    5 6 14 13;
    6 2 7 14;
    7 8 15 14;
    3 9 15 8;
    9 10 16 15;
    4 11 16 10;
    11 12 13 16;
    13 14 15 16
    ];

faces_e = [
    1 13 20 12;
    2 14 21 13;
    3 4 15 14;
    5 16 22 15;
    6 7 17 16;
    8 18 23 17;
    9 10 19 18;
    11 20 24 19;
    21 22 23 24
    ];

% define number and sequence
nv=size(vertices,1);
ne=size(edges,1);
neo=size(sides,1);
nei=size(creases,1);
nf=size(faces_v,1);
node=1:nv;
edge=1:ne;
sides_idx=1:neo; %index of outer edges
sides_idx=sides_idx';
creases_idx=neo+1:neo+nei; % index of inner edges
creases_idx=creases_idx';
face_idx=1:nf;             % face index
iR = creases_idx - neo; % Rotation angle index

ns=size(faces_v,1)*2;
nm=ne+ns;

qunits=zeros(size(faces_v,1),nm);
struts=zeros(ns,2);
k=1;

for i=1:size(faces_v,1)
    vertex_se=faces_v(i,:);
    edge_se=faces_e(i,:);
    x=vertices(vertex_se,1);
    y=vertices(vertex_se,2);
    z=vertices(vertex_se,3);
    C=[1	-1	0	0;
        0	1	-1	0;
        0	0	1	-1;
        -1	0	0	1;
        1	0	-1	0;
        0	1	0	-1];
    u = C*x;
    v = C*y;
    w = C*z;
    l = (u.^2 + v.^2 + w.^2) .^0.5;
    D = [C'*diag(u)/diag(l); C'*diag(v)/diag(l); C'*diag(w)/diag(l)];
     Sf=null(D);
    Sf=Sf/norm(Sf);
    q=sign(Sf(1))*Sf./l;

     for j=1:4
         qunits(i,edge_se(j))=q(j);
     end

    struts(k,:)=[vertex_se(1),vertex_se(3)];
    qunits(i,ne+k)=q(5);
    k=k+1;
    struts(k,:)=[vertex_se(2),vertex_se(4)];
    qunits(i,ne+k)=q(6);
    k=k+1;
end

CON=[edges;struts];
C=zeros(nm,nv);
for i = 1:nm      % connectivity matrix
    C( i, CON(i,1) ) = 1;
    C( i, CON(i,2) ) = -1;
end

x=vertices(:,1);
y=vertices(:,2);
z=vertices(:,3);

% rotate axis
alpha=pi/4;
I = eye(nv);
c = cos(alpha);
s = sin(alpha);
xtemp = x;
ytemp = y;
x = [c*I -s*I]*[xtemp; ytemp];
y = [s*I c*I]*[xtemp; ytemp];


%%  define indices of four vertices that decide rotation angle

iRotation=zeros(nei,4);
for i=1:nei
ia=creases_idx(i);
idx_j=creases(i,1);
idx_k=creases(i,2);
[index_f,~]=find(faces_e==ia);
index_f1=index_f(1);
index_f2=index_f(2);
face1_e=faces_e(index_f1,:);
face2_e=faces_e(index_f2,:);

edges1= edges(face1_e,:);
edges2= edges(face2_e,:);

% counterclockwise find node 3/4
   [rowj,~]=find(edges1==idx_j);
   [rowk,~]=find(edges1==idx_k);
   icc=intersect(rowj,rowk);
   if icc==1
       icc=length(edges1);
   else
       icc=icc-1;
   end
   idx_i=setdiff(edges1(icc,:),[idx_j idx_k]);
   [rowj,~]=find(edges2==idx_j);
   [rowk,~]=find(edges2==idx_k);
   icc=intersect(rowj,rowk);
   if icc==1
       icc=length(edges2);
   else
       icc=icc-1;
   end
   idx_l=setdiff(edges2(icc,:),[idx_j idx_k]);

xi=x(idx_i);  yi=y(idx_i);  zi=z(idx_i);
xj=x(idx_j);  yj=y(idx_j);  zj=z(idx_j);
xk=x(idx_k);  yk=y(idx_k);  zk=z(idx_k);

rij=[xi-xj,yi-yj,zi-zj];
rkj=[xk-xj,yk-yj,zk-zj];

Fabn=cross(rkj,rij);
if Fabn(3)>0
    iRotation(i,1)=idx_i;
    iRotation(i,2)=idx_j;
    iRotation(i,3)=idx_k;
    iRotation(i,4)=idx_l;
else
    iRotation(i,1)=idx_i;
    iRotation(i,2)=idx_k;
    iRotation(i,3)=idx_j;
    iRotation(i,4)=idx_l;
end
end

%% initial mechanical settings
plevel=1e7; %prestress level
q=plevel*sum(qunits,1);
tolmech=1e-3; %mechanism tolerence
maxstep=0.1; %max step of form-finding
lambda=1e3; %weight of J12 relative to K22 in constrained form-finding

k0(1:length(q))=1e7; % axial stiffness of cables
placestrut=find(q<=0);
struts=CON(placestrut,:);
k0(placestrut)=1e7; %axial stiffness of struts
q0=q;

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

    if ismember(k,[16 23])
    plot3([x(idx_start), x(idx_end)], [y(idx_start), y(idx_end)],...
        [z(idx_start), z(idx_end)], 'r--', 'LineWidth', 0.5);
    elseif ismember(k,19)
            plot3([x(idx_start), x(idx_end)], [y(idx_start), y(idx_end)],...
        [z(idx_start), z(idx_end)], 'b--', 'LineWidth', 0.5);
    elseif ismember(k,1:12)
          plot3([x(idx_start), x(idx_end)], [y(idx_start), y(idx_end)],...
       [z(idx_start), z(idx_end)], 'k-', 'LineWidth', 1);
    else
       plot3([x(idx_start), x(idx_end)], [y(idx_start), y(idx_end)],...
       [z(idx_start), z(idx_end)], 'k--', 'LineWidth', 0.5);
    end

    text((x(idx_start) + x(idx_end))/2, (y(idx_start) + y(idx_end))/2,...
        (z(idx_start) + z(idx_end))/2, num2str(k), ...
        'FontSize', 8, ...
        'Color', 'r', ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle');
end
set(gcf, 'Color', 'w')
axis off; axis equal; axis tight;
view([0,90])

figure(2);
drawTensegrity3D(edges, struts, [], vertices, 10*x, 10*y, 10*z,con);
set(gcf, 'Color', 'w')
axis off; axis equal; axis tight;
view([0,90])

figure(3);
drawPaper(10*x,10*y,10*z,edges,faces_v);
set(gcf, 'Color', 'w')
axis off; axis equal; axis tight;
xlim([-30 30]);
ylim([-30 30]);
zlim([-30 30]);
view([0,70])
drawnow

%% bifurcation

tic
fixX = 13;
fixY = [13 16];
fixZ = [13 14 15];
MVassign = [pi -pi pi -pi -pi pi pi -pi pi pi -pi pi]'; %type4

stepratio = 0.01;
numSteps = 1/stepratio;

[Tf, nf] = TransformationFixed(fixX, fixY, fixZ, nv);
[K, ~, ~, ~] = tangentStiffness(x, y, z, C, L0_1, k0, Tf);
nodeSequence = Tf * (1:3*nv)';
freeSequence = nodeSequence(nf+1:end);
dk = zeros(nf,1);
d = zeros(3*nv,1);
energy = zeros(1,numSteps);
XYZ_iter = cell(1,numSteps);
Rotangle_iter = zeros(nei,numSteps);
previousRotangle = Rotangle_initial;

% Fold
for iter = 1:numSteps
     % target rotation angles
     fprintf('Step: %d/%d\n', iter, numSteps);
     iconR = [16 23 19]-neo;

    dtheta = stepratio * MVassign (iconR);

    J = TransformationD2R(nei,nv,iRotation,x,y,z);
    J12 = J(iconR,freeSequence);
    K22 = K(freeSequence,freeSequence);
    Pk = eye(size(K22, 2)) - pinv(K22,tolmech)*K22;
 
    Rotangle0 = RotationAngle_unwrap(nei,iRotation,x,y,z,previousRotangle);

    % folding path linear prediction
    du=Pk*pinv(J12*Pk,tolmech)*dtheta;
    dt = [dk; du];
    d(nodeSequence) = dt;
 
    % check
    dtheta_temp=J*d;
    risidual_K=K*d;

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
fprintf('Square-twist Type 4 completed in %.3f s.\n', elapsedSeconds);

if plotIterations
    plotConfigurationHistory(XYZ_iter,edges,faces_v,10,[0,70], ...
        [-30 30; -30 30; -30 30]);
end

%% plot rotation angle 

markcrease=(21:24)-neo;

figure(4);
hold on
scatter(0:iter,[Rotangle_initial(markcrease), Rotangle_iter(markcrease,1:iter)])
ylim([-pi, pi]) 

yticks(-2*pi:pi/2:2*pi) 
yticklabels({'-2\pi','-3\pi/2','-\pi','-\pi/2','0', '\pi/2', '\pi', '3\pi/2', '2\pi'})
ylabel('Rotation angles')
xlabel('Iteration')
legend('\theta_{a}','\theta_{b}','\theta_{c}','\theta_{d}')
grid on
fontsize(15,'points');


for i=1:iter
    if i==1
    error(i)=(Rotangle_iter(12,i)-Rotangle_initial(12))-stepratio*(-pi);
    else
    error(i)=(Rotangle_iter(12,i)-Rotangle_iter(12,i-1))-stepratio*(-pi);
    end
end

figure;
plot(1:iter, error, '-o', 'LineWidth', 1.2, 'MarkerSize', 4);
grid on;
xlabel('Iteration');
ylabel('Relative error');
set(gca, 'FontSize', 14, 'LineWidth', 0.8, 'TickDir', 'out');

%% plot strain energy
figure;
plot(0:numSteps,[en0 energy],'LineWidth',1.5)
xlabel('Iteration')
ylabel('Strain energy')
grid on
fontsize(15,'points');


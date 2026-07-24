% Simulate the displacement-controlled response of square-twist Type 1.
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

% Combine boundary and crease connectivity before building the panels.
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


%% initial mechanical settings
plevel=2e6; %prestress level
q=plevel*sum(qunits,1);
tolmech=1e-3; %mechanism tolerence
maxstep=0.1; %max step of form-finding
UniformView = [0,90];

k0(1:length(q))=1e7; % axial stiffness of cables
placestrut=find(q<=0);
struts=CON(placestrut,:);
k0(placestrut)=1e7; %axial stiffness of struts
q0=q;

u = C*x;
v = C*y;
w = C*z;
l = (u.^2 + v.^2 + w.^2) .^0.5;
L=diag(l);
L0_1 = inv(diag(k0))*diag(q) + inv(diag(l));
l0_1 = diag(L0_1);
en0 = 0.5*trace(diag(k0)*(L-inv(L0_1)).^2*L0_1);

x0 = x;
y0 = y;
z0 = z;


figure(1);
hold on
for k = 1:ne
    idx_start = edges(k, 1);
    idx_end = edges(k, 2);
    plot3([x(idx_start), x(idx_end)], [y(idx_start), y(idx_end)],...
        [z(idx_start), z(idx_end)], 'k-', 'LineWidth', 0.5);
    text((x(idx_start) + x(idx_end))/2, (y(idx_start) + y(idx_end))/2,...
        (z(idx_start) + z(idx_end))/2, num2str(k), ...
        'FontSize', 8, ...
        'Color', 'r', ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle');
end
for j=1:nv   % node sequence
    text(x(j), y(j), z(j), [' ' num2str(j)], 'FontSize', 12, 'Color', 'b');
end
set(gcf, 'Color', 'w')
axis off; axis equal; axis tight;
view(UniformView)

figure(2);
drawTensegrity3D(edges, struts, [], vertices, 10*x, 10*y, 10*z,[]);
set(gcf, 'Color', 'w')
axis off; axis equal; axis tight;
view(UniformView)

figure(3);
drawPaper(x,y,z,edges,faces_v);
set(gcf, 'Color', 'w')
axis off; axis equal; axis tight;
view(UniformView)
drawnow

%% simulation step1
tic

stepratio1 = 0.05;
delta1 = 0.01;
pd1 = stepratio1*delta1;
numSteps1 = 1/stepratio1;

fixX = 16;
fixY = [16 13 ];
fixZ = [16 13 14 15];
conX = [];
conY = [];
conZ = [1 2 3 4];

con=[conX nv+conY 2*nv+conZ];
[T, nf, nc] = Transformation(fixX, fixY, fixZ, conX, conY, conZ, nv);
nfc = nf + nc;
dk=zeros(nfc,1);

node_sequence = T*(1:3*nv)';
constrained_sequence = node_sequence(1:nfc);
free_sequence = node_sequence(nfc+1:end);
num_dk = zeros(1, nc);
for i = 1:nc
   num_dk(i)=find(node_sequence==con(i));
end
[K, ~, ~, ~] = tangentStiffness(x, y, z, C, L0_1, k0, T);
Pk = zeros(3*nv-nfc,1);
d = zeros(3*nv,1);
energy1 = zeros(1,numSteps1);
XYZ_iter1 = cell(1,numSteps1);

% Fold
for iter1 = 1:numSteps1

    dk(:) = 0;
    dk(num_dk(1))= pd1;
    dk(num_dk(2))= pd1;
    dk(num_dk(3))= pd1;
    dk(num_dk(4))= pd1;

    K21 = K(free_sequence, constrained_sequence);
    K22 = K(free_sequence, free_sequence);
    du = pinv(K22) * (Pk - K21 * dk);
    dt = [dk; du];
    d(node_sequence) = dt;

    x = x + d(1:nv);
    y = y + d(nv+1 : 2*nv);
    z = z + d(2*nv +1 : 3*nv);
    x=real(x);
    y=real(y);
    z=real(z);

     % form-finding
      dk = zeros(nfc,1);
    [x, y, z, en, K, ft] = formFinding(x, y, z, nv, nfc, k0, ...
    C, T, L0_1, maxstep, dk);

    terminate=norm(ft(nfc+1:3*nv));
    fprintf([' terminate=',num2str(terminate)])
    deltaEnergy=en-en0;
    fprintf([' energy variation=',num2str(deltaEnergy),'\n'])

    x=real(x);
    y=real(y);
    z=real(z);
    XYZ=[x y z];

    energy1(iter1) = en;
    XYZ_iter1{iter1} = XYZ;

end

elapsedStep1 = toc;
fprintf('Square-twist Type 1, step 1 completed in %.3f s.\n', elapsedStep1);

%% simulation step2
tic

stepratio = 0.02;
delta = 2*sqrt(2);
pd = stepratio*delta;
numSteps = 1/stepratio;

fixX = 16;
fixY = [16 13 ];
fixZ = [16 13 14 15];
conX = [2 4];
conY = [1 3];
conZ = [];

con=[conX nv+conY 2*nv+conZ];
con_idx = [conX conY conZ];
[T, nf, nc] = Transformation(fixX, fixY, fixZ, conX, conY, conZ, nv);
nfc = nf + nc;
dk=zeros(nfc,1);

node_sequence = T*(1:3*nv)';
constrained_sequence = node_sequence(1:nfc);
free_sequence = node_sequence(nfc+1:end);
num_dk = zeros(1, nc);
for i = 1:nc
   num_dk(i)=find(node_sequence==con(i));
end
[K, ~, ~, ~] = tangentStiffness(x, y, z, C, L0_1, k0, T);
Pk = zeros(3*nv-nfc,1);
d = zeros(3*nv,1);
df = zeros(3*nv,1);
energy = zeros(1,numSteps);
ft_iter = cell(1,numSteps);
XYZ_iter = cell(1,numSteps);

% Fold
for iter = 1:numSteps

    dk(:) = 0;
    dk(num_dk(1))= -pd;
    dk(num_dk(2))= pd;
    dk(num_dk(3))= pd;
    dk(num_dk(4))= -pd;

    K21 = K(free_sequence, constrained_sequence);
    K22 = K(free_sequence, free_sequence);
    du = pinv(K22) * (Pk - K21 * dk);
    dt = [dk; du];
    d(node_sequence) = dt;

    df(:) = 0;
    df(constrained_sequence) = dk;   % prescribed displacement

    x = x + d(1:nv);
    y = y + d(nv+1 : 2*nv);
    z = z + d(2*nv +1 : 3*nv);
    x=real(x);
    y=real(y);
    z=real(z);

     % form-finding
      dk = zeros(nfc,1);
    [x, y, z, en, K, ft] = formFinding(x, y, z, nv, nfc, k0, ...
    C, T, L0_1, maxstep, dk);

    terminate=norm(ft(nfc+1:3*nv));
    fprintf([' terminate=',num2str(terminate)])
    deltaEnergy=en-en0;
    fprintf([' energy variation=',num2str(deltaEnergy),'\n'])

    x=real(x);
    y=real(y);
    z=real(z);
    XYZ=[x y z];

    energy(iter) = en;
    ft_iter{iter} = ft;
    XYZ_iter{iter}= XYZ;

end

ft_generation=zeros(numSteps,4);
for i=1:numSteps
    ft=ft_iter{i};
ft_generation(i,1)=ft(num_dk(1));
ft_generation(i,2)=ft(num_dk(2));
ft_generation(i,3)=ft(num_dk(3));
ft_generation(i,4)=ft(num_dk(4));
end

elapsedStep2 = toc;
fprintf('Square-twist Type 1, step 2 completed in %.3f s.\n', elapsedStep2);

if plotIterations
    plotConfigurationHistory(XYZ_iter1,edges,faces_v,10,[0,0], ...
        [-30 30; -30 30; -10.5 10.5]);
    plotConfigurationHistory(XYZ_iter,edges,faces_v,10,[0,60], ...
        [-30 30; -30 30; -30 30]);
end

%% analyse
blue = [0 0.4470 0.7410];
figure(4);
hold on
plot(pd*(0:numSteps),[en0 energy],'LineWidth',1.5)
scatter(pd*(0:numSteps),[en0 energy],'o','filled','MarkerFaceColor','w','MarkerEdgeColor',blue)
xlim([-0.25 3])
ylim([4e6 5e6])
ylabel('Strain energy')
xlabel('Displacement')
grid on
fontsize(15,'points');




% Miura-ori snap-through analysis with sparse solver coefficients.
clear
clc
close all

projectRoot = fileparts(mfilename('fullpath'));
addpath(projectRoot);
plotIterations = true;

%% Flat Miura-ori geometry
a = 1;
b = 1;
alpha = 60*(pi/180);
m = 10;
n = 10;
vertices = [];

for i = 0:m
    for j = 0:n
        if mod(j, 2) == 0
            x = i * a;
            y = j * b * sin(alpha);
        else
            x = i * a + b * cos(alpha);
            y = j * b * sin(alpha);
        end
        vertices = [vertices; x, y];
    end
end
vertices=[vertices zeros(size(vertices,1),1)];

sides=[];
creases=[];
%left
for i = 1:n
    sides=[sides;i i+1];
end
%bottom
for i = 1:m
    sides=[sides;(i-1)*(n+1)+1 i*(n+1)+1];
end
%right
for i = 1:n
    sides=[sides;(n+1)*m+i (n+1)*m+i+1];
end
%up
for i = 1:m
    sides=[sides;i*(n+1) (i+1)*(n+1)];
end

% horizental
for i=1:m
    for j=1:n-1
        index1=(i-1)*(n+1)+j+1;
        index2=(i-1)*(n+1)+j+1+n+1;
        creases=[creases;index1 index2];
    end
end
% vertical
for i=1:m-1
    for j=1:n
        index1=i*(n+1)+j;
        index2=i*(n+1)+j+1;
        creases=[creases;index1 index2];
    end
end
edges=[sides;creases];

faces_v=[];
faces_e=[];
for i = 1:m
    for j = 1:n
        base = (i-1)*(n+1)+j;
        base2 = base+n+1;
        base3 = base+n+2;
        base4 = base+1;
        faces_v=[faces_v;base base2 base3 base4];
        [in1,~]=find(edges==base);
        [in2,~]=find(edges==base2);
        [in3,~]=find(edges==base3);
        [in4,~]=find(edges==base4);
        faces_e=[faces_e;intersect(in1,in2) intersect(in2,in3) intersect(in3,in4) intersect(in1,in4)];
    end
end

% define number and sequence
nv=size(vertices,1);
ne=size(edges,1);
neo=size(sides,1);
nei=size(creases,1);
nf=size(faces_v,1);
creases_idx=neo+1:neo+nei; % index of inner edges
creases_idx=creases_idx';

ns=size(faces_v,1)*2;
nm=ne+ns;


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
% Convert once after assembly so all repeated stiffness operations are sparse.
C=sparse(C);

%% Load the folded starting state
% This small input data file replaces a costly preliminary folding analysis.
initialState=load(fullfile(projectRoot,'nodalcoordinate_FoldingMiura.mat'), ...
    'x','y','z');
x=initialState.x;
y=initialState.y;
z=initialState.z;

%% Snap-through model settings

plevel= 1.3e5; %prestress level
q=plevel*sum(qunits,1);
maxstep=0.1; %max step of form-finding
UniformView = [144,40];

k0=1e7*ones(1,numel(q)); % axial stiffness of cables
placestrut=find(q<=0);
struts=CON(placestrut,:);
k0(placestrut)=1e7; %axial stiffness of struts
u = C*x;
v = C*y;
w = C*z;
l = (u.^2 + v.^2 + w.^2) .^0.5;
L=diag(l);
L0_1 = inv(diag(k0))*diag(q) + inv(diag(l));
en0 = 0.5*trace(diag(k0)*(L-inv(L0_1)).^2*L0_1);

con=[];



figure(2)
drawTensegrity3D(edges, struts, [], vertices, 10*x, 10*y, 10*z,con);
set(gcf, 'Color', 'w')
axis off; axis equal; axis tight;
view(UniformView)

stepratio = 1/100;
delta = 1.2;
pd = stepratio*delta;

fixX = [1:11:111 11:11:121];
fixY = [1:11:111 11:11:121];
fixZ = [1:11:111 11:11:121];
conX = [];
conY = [];
conZ = [61];
con=[conX nv+conY 2*nv+conZ];
[T, nf, nc] = Transformation(fixX, fixY, fixZ, conX, conY, conZ, nv);
T=sparse(T);
nfc = nf + nc;
dk=zeros(nfc,1);

node_sequence = T*(1:3*nv)';
num_dk = zeros(1, nc);
for i = 1:nc
   num_dk(i)=find(node_sequence==con(i));
end
numSteps = 1/stepratio;
constrainedSequence = node_sequence(1:nfc);
freeSequence = node_sequence(nfc+1:end);
Pk = zeros(3*nv-nfc,1);
d = zeros(3*nv,1);
ft_generation = zeros(1,numSteps);
energy = zeros(1,numSteps);
XYZ_iter = cell(1,numSteps);
[K, ~, ~, ~] = tangentStiffness(x, y, z, C, L0_1, k0, T);
if ~issparse(C) || ~issparse(T) || ~issparse(K)
    error('miuraSnapThroughSparse:SparseAssembly', ...
        'C, T, and K must remain sparse before the incremental solve.');
end
solverCoreTime=0;

% Fold
for iter = 1:numSteps
    fprintf('Step %d/%d\n', iter, numSteps);
    solverStepTimer=tic;
    dk(num_dk) = -pd;
    K21 = K(freeSequence,constrainedSequence);
    K22 = K(freeSequence,freeSequence);
    du = K22 \ (Pk - K21 * dk);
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
    solverCoreTime=solverCoreTime+toc(solverStepTimer);

    terminate=norm(ft(nfc+1:3*nv));
    fprintf([' terminate=',num2str(terminate)])
    deltaEnergy=en-en0;
    fprintf([' energy variation=',num2str(deltaEnergy),'\n'])

    x=real(x);
    y=real(y);
    z=real(z);
    ft_generation(iter) = ft(num_dk);
    energy(iter) = en;
    XYZ_iter{iter} = [x y z];
end


fprintf('Solver-core wall time: %.3f s\n',solverCoreTime);

if plotIterations
    plotConfigurationHistory(XYZ_iter,edges,faces_v,1,UniformView, ...
        [0 10; 0 10; -2 0.2]);
end

figure(4)
plot(pd*(0:numSteps),[en0 energy],'LineWidth',1.5)
ylabel('Total energy')
xlabel('Displacement')
grid on
fontsize(15,'points');


figure(5)
hold on
plot(pd*(0:iter),[0 -1*ft_generation(1:iter)],'LineWidth',1.5)
legend('Tensegrity model')
ylabel('Reactive force')
xlabel('Displacement')
grid on
fontsize(15,'points');

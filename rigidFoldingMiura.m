% Simulate the rigid-folding path and Poisson response of a Miura-ori sheet.
clear
clc
close all
projectRoot = fileparts(mfilename('fullpath'));
addpath(projectRoot);
plotIterations = true;
%% tensegrity modeling
% Define the unit-cell geometry and mesh resolution.
a = 1;
b = 1;
alpha = 60*(pi/180);
m = 10;
n = 10;
vertices = [];

% Generate the staggered planar Miura nodes.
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

% Build boundary edges and internal creases.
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

% Build quadrilateral faces and their edge indices.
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

x=vertices(:,1);
y=vertices(:,2);
z=vertices(:,3);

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
for j = 1:length(edges1)
   [rowj,~]=find(edges1==idx_j);
   [rowk,~]=find(edges1==idx_k);
   icc=intersect(rowj,rowk);
   if icc==1
       icc=length(edges2);
   else
       icc=icc-1;
   end
   idx_i=setdiff(edges1(icc,:),[idx_j idx_k]);
end
for j = 1:length(edges2)
   [rowj,~]=find(edges2==idx_j);
   [rowk,~]=find(edges2==idx_k);
   icc=intersect(rowj,rowk);
   if icc==1
       icc=length(edges2);
   else
       icc=icc-1;
   end
   idx_l=setdiff(edges2(icc,:),[idx_j idx_k]);
end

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
lambda=1e2; %weight of J12 relative to K22 in constrained form-finding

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
width_initial = max(x)-min(x);
length_initial = max(y)-min(y);

P1=[x(1),y(1),z(1)];
P2=[x(2),y(2),z(2)];
P3=[x(3),y(3),z(3)];
phi_initial = acos(dot(P1-P2, P3-P2) / (norm(P1-P2)*norm(P3-P2)));


con=[];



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
view([0,90])

figure(2);
drawTensegrity3D(edges, struts, [], vertices, 10*x, 10*y, 10*z,con);
set(gcf, 'Color', 'w')
axis off; axis equal; axis tight;
view([0,90])

figure(3);
drawPaper(x,y,z,edges,faces_v);
set(gcf, 'Color', 'w')
axis off; axis equal; axis tight;
    xlim([-2 11]);
    ylim([-2 11]);
    zlim([-2 0.2]);
view([0,90])
drawnow

%% bifurcation

tic

fixX = 61;
fixY = [61 83];
fixZ = [61 83 85];

MVassign_hor=repmat([pi, -pi],1,m*(n-1)/2);
MVassign_ver=[];
for i=1:m-1
   MVassign_ver=[MVassign_ver ones(1,n)*pi*(-1)^i];
end
MVassign=[MVassign_hor MVassign_ver]';

stepratio = 0.02;
numSteps = round(1/stepratio);

[Tf, nf] = TransformationFixed(fixX, fixY, fixZ, nv);
[K, ~, ~, ~] = tangentStiffness(x, y, z, C, L0_1, k0, Tf);
nodeSequence = Tf * (1:3*nv)';
freeSequence = nodeSequence(nf+1:end);

% The controlled creases and their target increments are fixed for all steps.
iconR = (131:220) - neo;
dtheta = stepratio * MVassign(iconR);
dk = zeros(nf,1);
d = zeros(3*nv,1);

% Preallocate the histories used by the post-processing sections.
Rotangle_iter = zeros(nei,numSteps);
width_iter = zeros(1,numSteps);
length_iter = zeros(1,numSteps);
phi_iter = zeros(1,numSteps);
XYZ_iter = cell(1,numSteps);
previousRotangle = Rotangle_initial;
en_iter=zeros(1,numSteps);
% Fold
for iter = 1:numSteps
     % target rotation angles
    fprintf('Step %d/%d',iter,numSteps);
    J = TransformationD2R(nei,nv,iRotation,x,y,z);
    J12 = J(iconR,freeSequence);
    K22 = K(freeSequence,freeSequence);
    % Pk = eye(size(K22, 2)) - pinv(K22,tolmech)*K22;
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
    [x, y, z, en, K]=formFindingConstrained(x, y, z, nv, nf, k0, ...
    C, Tf, L0_1, maxstep,dk,nei,iRotation,iconR,lambda);

    [~, ~, ~, ft] = tangentStiffness(x, y, z, C, L0_1, k0, Tf);
    P0 = zeros(3*nv-nf,1);
    Pk = P0 - ft(nf+1:3*nv);


    terminate = norm(Pk);
    fprintf([' terminate=',num2str(terminate)])

    deltaEnergy=en-en0;
    fprintf([' energy variation=',num2str(deltaEnergy),'\n'])


    x=real(x);
    y=real(y);
    z=real(z);
    XYZ=[x y z];

    P1=[x(1),y(1),z(1)];
    P2=[x(2),y(2),z(2)];
    P3=[x(3),y(3),z(3)];
    phi = acos(dot(P1-P2, P3-P2) / (norm(P1-P2)*norm(P3-P2)));

    %crease rotation angle
    Rotangle = RotationAngle_unwrap(nei,iRotation,x,y,z,previousRotangle);


    width = max(x)-min(x);
    length = max(y)-min(y);




    Rotangle_iter(:,iter)=Rotangle;
    previousRotangle=Rotangle;
    width_iter(iter)=width;
    length_iter(iter)=length;
    phi_iter(iter)=phi;
    XYZ_iter{iter}= XYZ;
    en_iter(iter)=en;
end

T=toc;
fprintf(['CPU.time=',num2str(T),'\n'])

if plotIterations
    plotConfigurationHistory(XYZ_iter,edges,faces_v,1,[0,90], ...
        [-2 11; -2 11; -2 0.2]);
end

%% poisson ratio analysis

length_a_initial=n*b*sin(phi_initial/2);
width_a_initial=m*a*(cos(alpha)/cos(phi_initial/2))+b*cos(phi_initial/2);

nu_a_initial= -1*(tan(phi_initial/2))^2*((m*(a/b)*cos(alpha)-(cos(phi_initial/2))^2)...
    /(m*(a/b)*cos(alpha)+(cos(phi_initial/2))^2));
nu_initial=-1*((width_iter(1)-width_initial)/width_initial)...
    /((length_iter(1)-length_initial)/length_initial);

for i=1:50
phi=phi_iter(i);
length_a(i)=n*b*sin(phi/2);

width_a(i) = m*a*(cos(alpha)/cos(phi/2))+b*cos(phi/2);

nu_a (i)= -1*(tan(phi/2))^2*((m*(a/b)*cos(alpha)-(cos(phi/2))^2)...
    /(m*(a/b)*cos(alpha)+(cos(phi/2))^2));

if i<50
nu_iter(i)=-1*((width_iter(i+1)-width_iter(i))/width_iter(i))...
    /((length_iter(i+1)-length_iter(i))/length_iter(i));
end
end

sigma_initial = rad2deg(Rotangle_initial(131-neo));
sigma = rad2deg(Rotangle_iter(131-neo,:));

blue = [0 0.4470 0.7410];
red  = [0.8500 0.3250 0.0980];

figure;
hold on;

yyaxis left
set(gca,'YColor',blue);
pL_iter = plot(-1*[sigma_initial sigma], [length_initial length_iter],'v',  'Color', blue, 'MarkerFaceColor','w', ...
               'MarkerSize', 7, 'LineWidth', 1);
pL_a    = plot(-1*[sigma_initial sigma], [length_a_initial length_a],  '-.', 'Color', blue, 'LineWidth', 1.0);

pW_iter = plot(-1*[sigma_initial sigma], [width_initial width_iter],'^',  'Color', blue, 'MarkerFaceColor','w', ...
               'MarkerSize', 7, 'LineWidth', 1);
pW_a    = plot(-1*[sigma_initial sigma], [width_a_initial width_a],   '--', 'Color', blue, 'LineWidth', 1.0);


ylabel('L/ W','Color',blue);

yyaxis right
set(gca,'YColor',red);
pN_a    = plot(-1*[sigma_initial sigma], [nu_a_initial nu_a],   '-',  'Color', red, 'LineWidth', 1.0);
pN_iter = plot(-1*[sigma_initial sigma(1:49)],[nu_initial nu_iter(1:49)],   'o',  'Color', red, 'MarkerSize', 10);

ylabel('Poisson''s ratio','Color',red);

yyaxis left;
xlabel('-\theta(\circ)');
set(gca,'FontSize',12,'LineWidth',0.8,'TickDir','out');
grid on; 

xlim([0 180]);

legend([pL_a pL_iter pW_a pW_iter pN_a pN_iter], ...
       {'L (analytical)','L (numerical)', ...
        'W (analytical)','W (numerical)', ...
        '\nu (analytical)','\nu (numerical)'});





%% rotation angle anlaysis

markcrease=[131 41]-neo;

figure;
hold on
scatter(0:iter,[Rotangle_initial(markcrease), Rotangle_iter(markcrease,1:iter)])
ylim([-pi, pi]) 

yticks(-2*pi:pi/2:2*pi) 
yticklabels({'-2\pi','-3\pi/2','-\pi','-\pi/2','0', '\pi/2', '\pi', '3\pi/2', '2\pi'})
ylabel('Rotation angles')
xlabel('Iteration')
legend('\theta_{1}','\theta_{2}')
grid on
fontsize(15,'points');

figure;
plot(0:numSteps,[en0, en_iter],'LineWidth',1.5)
xlabel('Iteration');
ylabel('Strain energy');
grid on
fontsize(15,'points');


for i=1:iter
    if i==1
    error(i)=(Rotangle_iter(131-neo,i)-Rotangle_initial(131-neo))-stepratio*(-pi);
    else
    error(i)=(Rotangle_iter(131-neo,i)-Rotangle_iter(131-neo,i-1))-stepratio*(-pi);
    end
end

figure;
plot(1:iter, error, '-o', 'LineWidth', 1.2, 'MarkerSize', 4);
grid on;
xlabel('Iteration');
ylabel('Relative error');
set(gca, 'FontSize', 14, 'LineWidth', 0.8, 'TickDir', 'out');

fprintf(['Rotation error=',num2str(sum(error))])


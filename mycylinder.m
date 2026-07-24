function mycylinder(x0, y0, z0, x1, y1, z1, r, n, c)
%MYCYLINDER Draw a colored cylinder between two three-dimensional points.
r = [r;r]; m = 2;
theta = (0:n)/n*2*pi;
sintheta = sin(theta); sintheta(n+1) = 0;

u = x1 - x0;
v = y1 - y0;
w = z1 - z0;
l = sqrt(u^2 + v^2 + w^2);
lxy = sqrt(u^2 + v^2);

alpha = acos(w/l);        % rotation in xz-plane

if u >= 0 && v >= 0          % rotation in xy-plane
    if lxy < 1e-7
        beta = 0;
    else
        beta = acos(u/lxy);
    end
else
    if u < 0 && v >= 0
        beta = pi - acos(-u/lxy);
    else
        if u < 0 && v < 0
            beta = pi + acos(-u/lxy);
        else
            if u >= 0 && v < 0
                beta = 2*pi - acos(u/lxy);
            end
        end
    end
end

Ca = cos(alpha); Sa = sin(alpha);
Cb = cos(beta);  Sb = sin(beta);
Rxz = [ Ca 0 Sa; 0 1 0; -Sa 0 Ca];
Rxy = [ Cb -Sb 0; Sb Cb 0; 0 0 1];
R = Rxy * Rxz;

x = r * cos(theta);
y = r * sintheta;
z = (0:m-1)'/(m-1) * ones(1,n+1) * l;

for j = 1:n+1
    for i = 1:m
        X = R * [x(i,j); y(i,j); z(i,j)];
        x(i,j) = x0 + X(1); y(i,j) = y0 + X(2); z(i,j) = z0 + X(3);
    end
end

C = zeros(2,n+1,3);
C(:,:,1) = c(1);
C(:,:,2) = c(2);
C(:,:,3) = c(3);
surf(x, y, z, C, 'EdgeColor', 'none');

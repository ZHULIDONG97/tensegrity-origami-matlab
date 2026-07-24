function mysphere(x0, y0, z0, r, n, color)
%MYSPHERE Draw a colored sphere centered at a three-dimensional point.
% -pi <= theta <= pi is a row vector.
% -pi/2 <= phi <= pi/2 is a column vector.
theta = (-n:2:n)/n*pi;
phi = (-n:2:n)'/n*pi/2;
cosphi = cos(phi); cosphi(1) = 0; cosphi(n+1) = 0;
sintheta = sin(theta); sintheta(1) = 0; sintheta(n+1) = 0;

x = x0 + r * cosphi*cos(theta);
y = y0 + r * cosphi*sintheta;
z = z0 + r * sin(phi)*ones(1,n+1);

C(1:n+1, 1:n+1, 1) = color(1);
C(1:n+1, 1:n+1, 2) = color(2);
C(1:n+1, 1:n+1, 3) = color(3);

surf(x, y, z, C, 'EdgeColor', 'none');

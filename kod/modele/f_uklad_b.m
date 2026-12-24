function [dy, y0] = f_uklad_b(~, Y)
% Prawa strona układu równań (b).
% Y = [x; y; z]

x = Y(1);
y = Y(2);
z = Y(3);

dx =  x - (1/4)*x*y;
dy_ = -y + (1/10)*x*y - (3/10)*y*z;
dz = -z + (1/4)*y*z;

dy = [dx; dy_; dz];

if nargout > 1
    y0 = [8; 3; 2];
end